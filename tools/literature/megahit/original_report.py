"""Combine the two verified historical assembly results into a public aggregate."""
import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case_json", nargs=2, type=Path)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--p054-controls", type=Path, required=True)
    args = p.parse_args()
    cases = {case["release"]:case for case in (json.loads(path.read_bytes()) for path in args.case_json)}
    assert set(cases) == {"1.1.4", "1.2.9"}
    old, new = cases["1.1.4"], cases["1.2.9"]
    assert old["inputs"] == new["inputs"] and old["jar_sha256"] == new["jar_sha256"]
    assert all(c["status"] == "PASS" for c in cases.values())
    sensitivity = json.loads(args.p054_controls.read_bytes())
    assert sensitivity["status"] == "PASS" and sensitivity["release"] == "1.2.9"
    assert sensitivity["jar_sha256"] == new["jar_sha256"] and sensitivity["inputs"] == new["inputs"]
    assert sensitivity["k_values"] == [27,43,71,99,127] and sensitivity["minimum_contig_length"] == 1000
    inputs = old["inputs"]
    result = dict(status="PASS", jar_sha256=old["jar_sha256"],
                  dataset="Public wild-type PCC 7942 and PCC 6803 freshwater whole-genome read libraries",
                  pairs=sum(run["pairs"] for run in inputs["runs"].values()),
                  bases=sum(run["bases"] for run in inputs["runs"].values()),
                  threads_per_release=1, max_memory_bytes_per_release=4000000000,
                  minimum_contig_length=200, inputs=inputs, cases=cases, p054_option_sensitivity=sensitivity,
                  reference_alignment_method="MUMmer 3.23, nucmer --maxmatch, delta-filter -1, show-coords -THrcl. Coverage is the union of closed alignment intervals per replicon or contig. Identity weights the reported two-decimal identity by reference alignment length.",
                  scope="Independent public freshwater assembly qualification across two historical releases. Their historical paper samples were outside this benchmark.")
    with args.out.open("x") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
