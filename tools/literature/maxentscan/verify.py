# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the native MaxEntScan operation to both upstream Perl programs on P193 Table S1."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from decimal import Decimal
import xml.etree.ElementTree as ET
import zipfile


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path):
    """Yield the two original identifiers per event, retaining repeated tissue observations."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(path) as book:
        def text(cell):
            return "".join(node.text or "" for node in cell.iter(ns + "t"))

        strings = [text(s) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open("xl/worksheets/sheet1.xml") as sheet:
            next_row = 6
            for _, row in ET.iterparse(sheet):
                if row.tag != ns + "row":
                    continue
                values = {}
                for cell in row.iter(ns + "c"):
                    col = cell.attrib["r"].rstrip("0123456789")
                    value = cell.findtext(ns + "v")
                    if cell.get("t") == "s":
                        value = strings[int(value)]
                    elif cell.get("t") == "inlineStr":
                        value = text(cell)
                    if value is not None:
                        values[col] = value
                n = int(row.attrib["r"])
                row.clear()
                if n < 6 or not values:
                    continue
                assert n == next_row, (n, next_row)
                next_row += 1
                if n == 6:
                    assert (values["B"], values["D"]) == ("Intron", "Variant")
                else:
                    yield values["B"], values["D"]


def enumerate_windows(rows):
    """Use oriented distances from the first and last intronic bases."""
    targets = defaultdict(list)
    excluded = {}
    for r, (intron, variant) in enumerate(rows, 1):
        chrom, left, right, symbols = intron.split("_")
        alleles_chrom, pos, ref, alt, build = variant.split("_")
        assert chrom == alleles_chrom and build == "b38"
        strands = set(symbols.split(","))
        assert strands in ({"+"}, {"-"})
        sign = 1 if strands == {"+"} else -1
        assert re.fullmatch("[ACGT]+", ref) and re.fullmatch("[ACGT]+", alt) and ref != alt
        if len(ref) != 1 or len(alt) != 1:
            excluded[r] = "non_snv"
            continue
        pos, left, right = int(pos), int(left), int(right)
        first, last = (left, right) if sign == 1 else (right, left)
        hit = False
        for site, start, lo, hi in (("donor", first, -3, 5), ("acceptor", last, -19, 3)):
            offset = sign * (pos - start)
            if lo <= offset <= hi:
                a, b = sorted((start + sign * lo, start + sign * hi))
                targets[chrom].append((b, a, sign, pos, ref, alt, (r, site)))
                hit = True
        if not hit:
            excluded[r] = "outside_window"
    return targets, excluded


def intervals(fasta):
    """Stream bounded FASTA chunks with 22 bases of overlap for spanning sites."""
    seen = set()
    chrom, length, tail, pending = None, 0, b"", b""
    with gzip.open(fasta, "rb") as src:
        while True:
            more = src.read(2 ** 21)
            block = pending + more
            if more:
                n = block.rfind(b"\n")
                assert n >= 0, "Expected line-wrapped UCSC FASTA"
                block, pending = block[:n + 1], block[n + 1:]
            for i, region in enumerate(block.split(b">")):
                if i:
                    header, region = region.split(b"\n", 1)
                    chrom = header.split()[0].decode("ascii")
                    assert chrom not in seen
                    seen.add(chrom)
                    length, tail = 0, b""
                chunk = region.translate(None, b"\r\n")
                if chunk:
                    assert chrom
                    previous = length
                    length += len(chunk)
                    yield chrom, previous - len(tail), length, tail + chunk
                    tail = (tail + chunk[-22:])[-22:]
            if not more:
                break


def allele_windows(fasta, targets):
    """Extract paired genomic windows independently of the native reference reader."""
    windows = {}
    complements = str.maketrans("ACGT", "TGCA")
    for group in targets.values():
        group.sort(reverse=True)
    for chrom, offset, end, data in intervals(fasta):
        group = targets.get(chrom)
        while group and group[-1][0] <= end:
            stop, start, sign, pos, ref, alt, key = group.pop()
            assert offset < start <= pos <= stop
            seq = data[start - offset - 1:stop - offset].decode("ascii").upper()
            assert set(seq) <= set("ACGT") and seq[pos - start] == ref, (key, chrom, pos)
            other = seq[:pos - start] + alt + seq[pos - start + 1:]
            pair = (seq, other)
            if sign < 0:
                pair = tuple(s.translate(complements)[::-1] for s in pair)
            assert key not in windows
            windows[key] = pair
    assert not any(targets.values()), "Some sites were absent from the FASTA"
    return windows


SCRIPTS = {
    "donor": ("maxentscan_score5.pl", "a0be2858f371a2788cfb3bcf28b65d3f9046fc4d82d24eb1bcbf25bfe2c06625"),
    "acceptor": ("maxentscan_score3.pl", "64a4ce50060f61b33d0960c105e9416036726b75a20f1e18d95742db18111050"),
}
MATRICES = ["me2x5", "splicemodels/splice5sequences"] + [f"splicemodels/me2x3acc{i}" for i in range(1, 10)]


def reference_scores(models, perl, windows, out):
    """Relocate the pinned Bioconda distribution in a private temporary directory."""
    expected, reports = {}, {}
    with tempfile.TemporaryDirectory(dir=out) as temp:
        folder = Path(temp)
        (folder / "splicemodels").mkdir()
        for name in MATRICES:
            shutil.copyfile(models / name, folder / name)
        for kind, (name, sha) in SCRIPTS.items():
            script = models / name
            assert digest(script) == sha, "Use Bioconda maxentscan-0_2004.04.21-pl5321hdfd78af_4 before prefix substitution"
            program, hits = re.subn(rb"/opt/conda/conda-bld/[^'\"\r\n]+/share/maxentscan-0_2004\.04\.21-4/",
                                    b"./", script.read_bytes())
            assert hits == (2 if kind == "donor" else 1)
            (folder / name).write_bytes(program)
            keys = sorted(key for key in windows if key[1] == kind)
            seqs = [s for key in keys for s in windows[key]]
            assert seqs and all(len(s) == (9 if kind == "donor" else 23) for s in seqs)
            (folder / "input.txt").write_bytes(("\n".join(seqs) + "\n").encode("ascii"))
            proc = subprocess.run([perl, name, "input.txt"], cwd=folder,
                                  check=True, capture_output=True, timeout=180)
            assert not proc.stderr.strip(), proc.stderr[:300]
            lines = proc.stdout.decode("ascii").splitlines()
            assert len(lines) == len(seqs)
            values = []
            for seq, line in zip(seqs, lines, strict=True):
                label, score = line.split("\t")
                assert label == seq and re.fullmatch(r"-?\d+\.\d\d", score)
                values.append(float(score))
            for i, key in enumerate(keys):
                expected[key] = (values[2 * i], values[2 * i + 1])
            reports[kind] = dict(script=name, sha256=sha, installed_script_sha256=digest(folder / name),
                                 stdout_sha256=hashlib.sha256(proc.stdout).hexdigest(), allele_scores=len(values))
    return expected, reports


def tsv(path):
    with path.open(encoding="utf8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            assert None not in row and None not in row.values()
            yield row


def compare(folder, rows, expected, excluded):
    # The original software prints two decimals. Do not use the rounded operands to compute a difference.
    actual_excluded = {}
    for row in tsv(folder / "excluded.tsv"):
        key = int(row["record"])
        assert key not in actual_excluded
        actual_excluded[key] = row["reason"]
    assert actual_excluded == excluded
    observed, xab2 = set(), []
    max_errors = Counter()
    for row in tsv(folder / "scores.tsv"):
        key = (int(row["record"]), row["site"])
        assert key in expected and key not in observed, key
        observed.add(key)
        ref, alt, diff = (float(row[c]) for c in ("ref_score", "alt_score", "diff"))
        assert all(math.isfinite(x) for x in (ref, alt, diff))
        assert math.isclose(diff, ref - alt, rel_tol=0, abs_tol=1e-12), key
        for col, score in zip(("ref", "alt", "diff"), (ref, alt, diff), strict=True):
            assert Decimal(row["MaxEntScan_" + col]) == Decimal(format(score, ".3f")), (key, col)
        for score, original in zip((ref, alt), expected[key], strict=True):
            assert float(format(score, ".2f")) == original, (key, score, original)
            max_errors[key[1]] = max(max_errors[key[1]], abs(score - original))
        if rows[key[0] - 1] == ("chr19_7623290_7623730_-", "chr19_7623728_T_C_b38"):
            assert key[1] == "donor"
            xab2.append((ref, alt))
    assert observed == set(expected)
    scored = {r for r, site in observed}
    assert scored.isdisjoint(excluded) and scored.union(excluded) == set(range(1, len(rows) + 1))
    assert len(xab2) == 27 and len(set(xab2)) == 1
    observed_pair = [float(format(n, ".2f")) for n in xab2[0]]
    return dict(scored_records=len(scored), scored_sites=Counter(s for i, s in observed),
                excluded=Counter(excluded.values()), matched_allele_scores_at_two_decimals=len(observed) * 2,
                maximum_absolute_difference_from_printed_scores=dict(max_errors),
                XAB2=dict(variant="rs2335521", intron="chr19_7623290_7623730_-", alleles=["T", "C"],
                          observations=len(xab2), published=[6.75, 2.99], calculated=xab2[0],
                          rounded=observed_pair, agrees_with_article=observed_pair == [6.75, 2.99]))


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("table_s1", "fasta", "models", "perl", "jar", "java", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    s1, fasta, models, jar, out = (p.resolve() for p in (args.table_s1, args.fasta, args.models, args.jar, args.out))
    hashes = dict(table_s1=digest(s1), hg38=digest(fasta), jar=digest(jar), verifier=digest(Path(__file__)),
                  matrices={name: digest(models / name) for name in MATRICES})
    assert hashes["table_s1"] == "b5cd213eaadb4f77926c13e54ca0ead0967082eb238ea1dd529fdc7f354d330c"
    assert hashes["hg38"] == "c1dd87068c254eb53d944f71e51d1311964fce8de24d6fc0effc9c61c01527d4"
    rows = list(table(s1))
    assert len(rows) == 31035 and len(set(rows)) == 21734
    out.mkdir()
    source = out / "events.tsv"
    with source.open("x", encoding="utf8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Intron", "Variant"])
        writer.writerows(rows)
    targets, excluded = enumerate_windows(rows)
    windows = allele_windows(fasta, targets)
    expected, programs = reference_scores(models, args.perl, windows, out)
    native = out / "native"
    subprocess.run([args.java, "-jar", jar, "study-stats", "maxentscan", "--input", source, "--format", "p193",
                    "--models", models, "--fasta", fasta, "--out", native, "--no-config", "--no-log"], check=True)
    result = compare(native, rows, expected, excluded)
    checks = {"events.tsv": digest(source)}
    for name in ("scores.tsv", "excluded.tsv"):
        checks[name] = digest(native / name)
    summary = dict(paper="P193", doi="10.1016/j.ajhg.2025.10.002", source="Table S1",
                   input_rows=len(rows), distinct_pairs=len(set(rows)), distinct_intron_labels=len({i for i, _ in rows}),
                   multiple_same_strand_labels=sum("," in i for i, _ in rows), input_sha256=hashes,
                   output_sha256=checks, controls=programs, comparison=result)
    with (out / "comparison.json").open("x", encoding="utf8", newline="\n") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print(json.dumps(result, sort_keys=True))
    if not result["XAB2"]["agrees_with_article"]:
        raise RuntimeError("XAB2 differs from the published scores. Check comparison.json before interpreting.")


if __name__ == "__main__":
    main()
