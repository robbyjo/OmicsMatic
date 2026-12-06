"""Compare the bounded Hifiasm outputs to both released HG00514 assembly intervals.

Use the complete primary alignments for all six deposited haplotypes to describe
region coverage. Haplotype numbering in Table S2 does not assign parental origin.
"""
import argparse
import json
from pathlib import Path
import subprocess

from study_hifiasm import COMMITS


def coverage(intervals):
    total = end = 0
    for start, stop in sorted(intervals):
        total += max(0, stop - max(start, end))
        end = max(end, stop)
    return total


def primary(rows):
    return [row.split("\t") for row in rows.splitlines() if "tp:A:P" in row.split("\t")[12:]]


def compare(mapper, study, out):
    registry = []
    for path in sorted((study / "P235-input").glob("*.paf")):
        rows = primary(path.read_text())
        assert rows
        registry.append(dict(assembly=path.stem, covered=coverage([(int(v[2]), int(v[3])) for v in rows]),
                             query_length=int(rows[0][1]), primary_segments=len(rows)))
    results = []
    for version in COMMITS:
        for hap in (1, 2):
            path = study / "P235-hifiasm" / (version + "-native") / ("asm.dip.hap%d.p_ctg.gfa" % hap)
            queries = out / ("%s-hap%d.fa" % (version, hap))
            with queries.open("x") as file:
                for line in path.read_text().splitlines():
                    fields = line.split("\t")
                    if fields[0] == "S":
                        assert fields[2] != "*"
                        file.write(">" + fields[1] + "\n" + fields[2] + "\n")
            for ref in (1, 2):
                target = study / "P235-regions" / ("HG00514-hap%d.fa" % ref)
                run = subprocess.run([str(mapper), "-cx", "asm10", str(target), str(queries)],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
                rows = primary(run.stdout.decode())
                if not rows:
                    raise ValueError("No primary alignment for regional reconstruction")
                results.append(dict(tag=version, graph_haplotype=hap, deposited_haplotype=ref,
                                    target_bp=int(rows[0][6]), target_covered=coverage([(int(v[7]), int(v[8])) for v in rows]),
                                    exact_matching_bases=sum(int(v[9]) for v in rows),
                                    alignment_columns=sum(int(v[10]) for v in rows),
                                    target_primary_alignments=len(rows)))
    return dict(deposited_regions=registry, local_assemblies_vs_deposit=results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("mapper", "study", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    a.out.mkdir(parents=True, exist_ok=False)
    receipt = compare(a.mapper, a.study, a.out)
    (a.out / "comparison.json").write_text(json.dumps(receipt, indent=2) + "\n")
