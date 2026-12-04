"""Check complete Arriba reports, published breakpoint oracles, and supporting STAR alignments."""
import argparse
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys

from run_human_validation import ASSEMBLY, PROFILES, sha

# Table 1 of Edgren et al., Genome Biology 2011, doi:10.1186/gb-2011-12-1-r6.
# Ensembl 87 uses the HGNC-approved symbol VMP1 for the former TMEM49.
PUBLISHED = {("BCAS4", "BCAS3"), ("ARFGEF2", "SULF2"), ("RPS6KB1", "VMP1")}
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def check_paired_input(paths, expected):
    from itertools import zip_longest
    sizes = [Counter(), Counter()]
    pairs = 0
    with gzip.open(paths[0], "rb") as one, gzip.open(paths[1], "rb") as two:
        for names in zip_longest(one, two):
            pairs += 1
            if None in names:
                raise ValueError("Input mates contain different numbers of records")
            ids = [n.rstrip().split()[0] for n in names]
            if not all(n.startswith(b"@") for n in ids) or ids[0].removesuffix(b"/1") != ids[1].removesuffix(b"/2"):
                raise ValueError("Pair identifiers disagree at record " + str(pairs))
            for idx, file in enumerate((one, two)):
                seq, plus, quality = file.readline().rstrip(), file.readline(), file.readline().rstrip()
                if not seq or not plus.startswith(b"+") or len(seq) != len(quality):
                    raise ValueError("Invalid FASTQ input at record " + str(pairs))
                sizes[idx][len(seq)] += 1
    if pairs != expected:
        raise ValueError("Reference input record count differs from the expected run")
    return {"paired_fragments": pairs, "matching_mate_identifiers": True,
            "read_length_histograms": [dict(sorted(d.items())) for d in sizes],
            "file_sha256": {p.name: sha(p) for p in paths}}


def table(path):
    csv.field_size_limit(sys.maxsize)
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[:2] != ["#gene1", "gene2"]:
            raise ValueError("Unrecognized published Arriba table header: " + str(path))
        rows = list(reader)
        if any(None in x or None in x.values() for x in rows):
            raise ValueError("Incomplete Arriba table row")
        return reader.fieldnames, rows


def locus(value):
    chrom, pos = value.rsplit(":", 1)
    return chrom.removeprefix("chr"), int(pos)


def endpoints(chrom, start, cigar):
    if cigar == "*" or start == 0:
        return []
    span = sum(int(n) for n, op in CIGAR.findall(cigar) if op in "MDN=X")
    return [(chrom.removeprefix("chr"), start), (chrom.removeprefix("chr"), start + span - 1)]


@contextmanager
def chimeric_records(directory, version):
    if version == "1.2.0":
        with (directory / "Chimeric.out.sam").open(encoding="utf-8") as stream:
            yield (line for line in stream if not line.startswith("@"))
    else:
        with subprocess.Popen(["samtools", "view", "-d", "SA", str(directory / "Aligned.out.bam")],
                              stdout=subprocess.PIPE, text=True) as proc:
            yield proc.stdout
            if proc.wait():
                raise ValueError("samtools could not read the input chimeric alignments")


def alignment_support(directory, version, calls):
    # Keep only identifiers of alignments whose boundary hits a tested locus. The supplementary
    # alignments provide both genomic pieces for each read mate. Raw names stay in memory.
    where = defaultdict(list)
    for i, row in enumerate(calls):
        for side in (1, 2):
            chrom, pos = locus(row["breakpoint" + str(side)])
            for delta in range(-3, 4):
                where[chrom, pos + delta].append((i, side, abs(delta)))
    hits = defaultdict(dict)
    alignments = 0
    with chimeric_records(directory, version) as stream:
        for line in stream:
            f = line.rstrip("\n").split("\t")
            flag = int(f[1])
            mate = (f[0], flag & 192)
            alignments += 1
            locations = endpoints(f[2], int(f[3]), f[5])
            for tag in f[11:]:
                if tag.startswith("SA:Z:"):
                    for partner in tag[5:].rstrip(";").split(";"):
                        if partner:
                            s = partner.split(",")
                            locations.extend(endpoints(s[0], int(s[1]), s[3]))
            for loc in locations:
                for i, side, distance in where.get(loc, []):
                    matches = hits[i, side]
                    matches[mate] = min(distance, matches.get(mate, distance))
    for i, call in enumerate(calls):
        left, right = hits[i, 1], hits[i, 2]
        shared = left.keys() & right.keys()
        call["input_mates_with_both_aligned_boundaries_exact"] = sum(left[k] == 0 and right[k] == 0 for k in shared)
        call["input_mates_with_both_aligned_boundaries_within_3bp"] = len(shared)
    return alignments


def verify(work, jar, version, dataset):
    key = version + "-" + dataset
    original = work / "direct" / key
    packaged = work / "packaged" / key / "results"
    direct_receipt = json.loads((original / "qualification-complete.json").read_text())
    package_receipt = json.loads((packaged.parent / "qualification-complete.json").read_text())
    if package_receipt["jar_sha256"] != sha(jar) or direct_receipt["arriba_sha256"] != PROFILES[version][2]:
        raise ValueError("Reference or packaged executable identifiers disagree")
    with (work / "refs" / (ASSEMBLY + ".fai")).open() as f:
        sizes = {r[0]: int(r[1]) for r in csv.reader(f, delimiter="\t")}
    reports, selected = [], []
    expected = PUBLISHED if dataset == "mcf7" else {("BCR", "ABL1")}
    for filename in ["fusions.tsv", "fusions.discarded.tsv"]:
        first, second = original / filename, packaged / filename
        header, rows = table(first)
        observed_header, other = table(second)
        if header != observed_header or rows != other:
            raise ValueError("Original and packaged report fields, order or values differ: " + key + "/" + filename)
        if sha(first) != direct_receipt["reports"][filename] or sha(second) != package_receipt["reports"][filename]:
            raise ValueError("Caller report changed after its original run")
        if sha(first) != sha(second):
            raise ValueError("The packaged preservation check differs at byte level")
        confidence = Counter()
        for row in rows:
            for s in (1, 2):
                chrom, pos = locus(row["breakpoint" + str(s)])
                if chrom not in sizes or not 0 < pos <= sizes[chrom]:
                    raise ValueError("Breakpoint outside the human reference")
            confidence[row["confidence"]] += 1
            if (row["#gene1"], row["gene2"]) in expected:
                fields = ["#gene1", "gene2", "breakpoint1", "breakpoint2", "type", "confidence", "direction1", "direction2",
                          "split_reads1", "split_reads2", "discordant_mates", "filters"]
                summary = {k: row[k] for k in fields}
                summary["report"] = filename
                selected.append(summary)
        reports.append({"filename": filename, "rows": len(rows), "columns": len(header),
                        "sha256": sha(first), "identical_bytes": True, "confidence": dict(sorted(confidence.items()))})
    accepted = [r for r in selected if r["report"] == "fusions.tsv"]
    file_oracle = None
    if dataset == "release":
        source = work / "controls" / version / "test/fusions.tsv"
        _, oracle = table(source)
        if len(oracle) != 1 or len(accepted) != 1:
            raise ValueError("Release fixture should give exactly one accepted BCR::ABL1 call")
        keys = ["#gene1", "gene2", "breakpoint1", "breakpoint2", "type", "direction1", "direction2"]
        if any(accepted[0][k] != oracle[0][k] for k in keys):
            raise ValueError("Original released breakpoint, orientation or event type differs")
        file_oracle = {"sha256": sha(source), "same_ordered_genes_breakpoints_type_and_directions": True,
                       "released_read_support": {k: oracle[0][k] for k in ["split_reads1", "split_reads2", "discordant_mates"]}}
    alignments = alignment_support(work / "aligned" / key, version, selected)
    return {"version": version, "star": PROFILES[version][0], "dataset": dataset, "jar_sha256": sha(jar),
            "reports": reports, "released_software_oracle": file_oracle, "target_calls_accepted": len(accepted),
            "target_gene_pairs_accepted": sorted({r["#gene1"] + "::" + r["gene2"] for r in accepted}),
            "reference_pairs_absent_from_accepted": sorted(a+"::"+b for a,b in expected
                                                        if not any((r["#gene1"],r["gene2"])==(a,b) for r in accepted)),
            "aligned_records_scanned_for_boundary_support": alignments, "selected_targets": selected}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    cases = [verify(a.work.resolve(), a.jar, v, ds) for v in PROFILES for ds in ["release", "mcf7"]]
    report = {"scope": "The software example is a 40-pair released control. The independent human example uses the complete public MCF-7 SRR064286 paired run. Table 1 PCR-validated three gene pairs; multiple or different junctions within a pair are reported separately. Alignment boundary counts count read mates with evidence at both loci, without Arriba's duplicate or support filtering.",
              "published_pair_source": "https://doi.org/10.1186/gb-2011-12-1-r6", "cases": cases}
    report["historical_STAR_2_7_3a"] = {
        "scope": "The modern Arriba 2.3.0 example recommends a newer STAR. At STAR 2.7.3a, chimeric multimapping above zero accepts Junctions only. For WithinBAM HardClip the original supported default used here is --chimMultimapNmax 0; --outFilterMultimapNmax remains 50.",
        "source": "https://github.com/alexdobin/STAR/tree/921a50b1b4730a2c8b6bffc03b85081e9de3f777/source"}
    failed = a.work / "failed-2.3.0-release-multimap50/aligned/Log.out"
    if failed.exists():
        failure = "EXITING because of fatal PARAMETERS error: --chimMultimapNmax > 0 (new chimeric detection) presently only works with --chimOutType Junctions"
        if failure not in failed.read_text():
            raise ValueError("Unexpected failure during incompatible historical option check")
        report["historical_STAR_2_7_3a"].update({"observed_original_diagnostic": failure,
                                                "rejected_run_log_sha256": sha(failed)})
    report["original_inputs"] = {
        "mcf7": check_paired_input([a.work / "reads" / ("SRR064286_" + str(i) + ".fastq.gz") for i in (1, 2)], 8412431),
        **{v + "-release": check_paired_input([a.work / "controls" / v / "test" / ("read" + str(i) + ".fastq.gz") for i in (1, 2)], 40)
           for v in PROFILES}}
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2)
        f.write("\n")
