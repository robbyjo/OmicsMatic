# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently check the six public tables, Hail coordinates and CSVs, then score test calls."""
import csv
import gzip
import hashlib
import json
import mmap
import subprocess
from collections import Counter
from decimal import Decimal
from pathlib import Path

from reference import CHAIN, TRAITS, sha, update


def pgs(inputs):
    path = inputs / "PGS000889.txt.gz"
    assert sha(path) == "2377539a8c5f6ad72fb9ae87c0ecc9fff2112ddfb8bf841675c36d1a6ad0f41e"
    with gzip.open(path, "rt") as source:
        rows = csv.DictReader((line for line in source if not line.startswith("#")), delimiter="\t")
        pairs = {}
        for row in rows:
            key = (row["chr_name"], row["chr_position"])
            assert key not in pairs
            pairs[key] = (row["effect_allele"], row["other_allele"], Decimal(row["effect_weight"]))
        assert len(pairs) == 9009
        return pairs


def offsets(data):
    # Plain, regularly wrapped UCSC hg38.fa. No Java or HTSJDK index is reused.
    start = 0
    refs = {}
    while start < len(data):
        end = data.find(b"\n", start)
        assert data[start:start+1] == b">" and end > start
        chrom = data[start + 1:end].split()[0].decode()
        first = data[end + 1:data.find(b"\n", end + 1) + 1]
        refs[chrom] = end + 1, len(first.strip()), len(first)
        start = data.find(b"\n>", end + 1)
        if start < 0:
            break
        start += 1
    return refs


def inspect(inputs, directory, hail, genome):
    lookup = offsets(genome)
    pairs = pgs(inputs)
    summary = {}
    examples = {}
    translation = str.maketrans("ACGT", "TGCA")
    assert hail["hail"] == "0.2.130" and hail["chain_sha256"] == sha(inputs / CHAIN)
    with (directory / "mapping.tsv").open() as handle, (directory / "coverage.tsv").open() as totals:
        audit = csv.reader(handle, delimiter="\t")
        next(audit)
        coverage = csv.DictReader(totals, delimiter="\t")
        for trait in TRAITS:
            original = inputs / (trait + "_PRS_weights.txt")
            control = hail["tables"][trait]
            assert sha(original) == control["sha256"]
            h = hashlib.sha256()
            counts = Counter()
            disagreements = admitted = rev = 0
            with original.open(encoding="utf-8-sig") as source, (directory / (trait + "_weights.csv")).open() as output:
                rows = csv.reader(source, delimiter="\t")
                next(rows)
                exported = csv.reader(output)
                assert next(exported) == ["variant_id", "weight", "contig", "position", "effect_allele", "noneffect_allele"]
                for i, (ident, allele, w, chrom, pos, first, second) in enumerate(rows, 1):
                    old, bp, a, b = ident.split(":")
                    assert (chrom, pos) == (old, bp) and {first, second} == {a, b} and a != b and allele in (a, b)
                    other = b if allele == a else a
                    if trait == "hypercholesterolemia":
                        assert pairs.pop((old, bp)) == (allele, other, Decimal(w))
                    else:
                        assert allele == first
                    disagreements += allele != first
                    t, row, key, dst, start, strand, ea, sixth, base, status, outrow = next(audit)
                    assert (t, row, key, ea, sixth) == (trait, str(i), ident, allele, first)
                    update(h, i, chrom, pos, dst, start, strand)
                    rev += strand == "-"
                    if dst == "NA":
                        assert start == strand == "NA" and status == "UNMAPPED"
                    elif "_" in dst:
                        assert status == "NONPRIMARY"
                    elif strand == "-" and max(len(a), len(b)) > 1:
                        assert status == "REVERSE_INDEL"
                    else:
                        offset, width, size = lookup[dst]
                        line, column = divmod(int(start) - 1, width)
                        assert chr(genome[offset + size * line + column]).upper() == base
                        if strand == "-":
                            allele, other = allele.translate(translation), other.translate(translation)
                        if len(allele) + len(other) > 2:
                            assert status == "REVIEW_ANCHOR" and allele[0] == other[0] == base
                        elif base not in (allele, other):
                            assert status == "REFERENCE_MISMATCH"
                        else:
                            assert status == ("COMPLEMENTED" if strand == "-" else "MATCH")
                    counts[status] += 1
                    if status in ("REVIEW_ANCHOR", "MATCH", "COMPLEMENTED"):
                        admitted += 1
                        assert str(admitted) == outrow
                        assert next(exported) == [ident, w, dst, start, allele, other]
                        if (trait, status, ea != sixth) not in examples and status != "REVIEW_ANCHOR":
                            examples[(trait, status, ea != sixth)] = (dst, start, base, other if base == allele else allele)
                    else:
                        assert outrow == "NA"
                assert next(exported, None) is None
            assert i == control["rows"] and h.hexdigest() == control["mapping_sha256"], trait
            assert counts["UNMAPPED"] == control["unmapped"] and rev == control["negative_strand"]
            observed = next(coverage)
            assert observed["trait"] == trait and int(observed["input"]) == i
            assert int(observed["exported"]) == admitted and int(observed["excluded"]) == i - admitted
            assert int(observed["effect_disagreements"]) == disagreements and int(observed["negative"]) == rev
            summary[trait] = dict(input=i, exported=admitted, excluded=i-admitted, events=dict(counts),
                                  column_disagreements=disagreements, hail_projection_sha256=h.hexdigest())
        assert not pairs and next(coverage, None) is None and next(audit, None) is None
    return summary, sorted(set(examples.values()))


def score(java, jar, directory, examples, work):
    calls = work / "calls.vcf"
    with calls.open("x", newline="") as out:
        out.write("##fileformat=VCFv4.2\n##reference=GRCh38\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tREF\tHET\tALT\n")
        for chrom, pos, ref, alt in examples:
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\n")
    output = work / "scores"
    subprocess.run([java, "-Xmx3g", "-jar", jar, "prs-validation", "aouprs", "--assembly", "GRCh38", "--mode", "mt",
                    "--vcf", calls, "--weights-dir", directory, "--out", output, "--no-log", "--no-config"], check=True)
    with (output / "full-precision.tsv").open() as handle:
        scores = csv.DictReader(handle, delimiter="\t")
        for trait in TRAITS:
            with (directory / (trait + "_weights.csv")).open() as source:
                positions = {(c, p) for c, p, _, _ in examples}
                weights = {(c, p): (float(w), a) for _, w, c, p, a, _ in list_header(source) if (c, p) in positions}
            assert weights
            for person in ("REF", "HET", "ALT"):
                row = next(scores)
                total = 0.0
                for c, p, r, a in examples:
                    if (c, p) in weights:
                        weight, effect = weights[c, p]
                        total += weight * {"REF": (r, r), "HET": (r, a), "ALT": (a, a)}[person].count(effect)
                assert row["trait"] == trait and row["s"] == person
                assert float(row["sum_weights"]) == total and int(row["N_variants"]) == len(weights)
        assert next(scores, None) is None


def list_header(stream):
    reader = csv.reader(stream)
    next(reader)
    return reader


def verify(java, jar, inputs, hail_file, work):
    work.mkdir()
    target = inputs / "hg38.fa"
    folder = work / "lifted"
    subprocess.run([java, "-Xmx2g", "-jar", jar, "prs-validation", "emerge", "--input-dir", inputs, "--target", target,
                    "--chain", inputs / CHAIN, "--negative", "complement", "--indels", "anchor",
                    "--out", folder, "--no-log", "--no-config"], check=True)
    hail = json.loads(hail_file.read_text())
    with target.open("rb") as stream, mmap.mmap(stream.fileno(), 0, access=mmap.ACCESS_READ) as genome:
        summary, examples = inspect(inputs, folder, hail, genome)
    score(java, jar, folder, examples, work)
    result = dict(models=summary, synthetic_loci=len(examples), synthetic_scores=18,
                  target_sha256=sha(target), pgs000889_exact_matches=9009)
    (work / "comparison.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    import sys
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    verify(sys.argv[1], *map(Path, sys.argv[2:]))
