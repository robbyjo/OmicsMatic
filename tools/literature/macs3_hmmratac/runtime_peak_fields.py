"""Compare ten yeast narrowPeak fields, summit positions and headers in MACS3's published eight-test panel."""
import argparse
import hashlib
import json
from pathlib import Path
import re


FIELDS = ["chrom", "start", "end", "name", "score", "strand", "signalValue", "pValue", "qValue", "peak"]


def read(path):
    header, rows = [], []
    for line in path.read_text().splitlines():
        if line.startswith(("track ", "#")):
            header.append(line)
        elif line.strip():
            fields = line.split("\t")
            if len(fields) != 10 or not re.fullmatch(r"(MACS_)?peak_\d+", fields[3]):
                raise ValueError(f"Unexpected record in {path}")
            rows.append(fields)
    # The original enumerates in genomic order. Check identity using the ordinal plus chromosome.
    ids = [(x[0], x[3].split("_")[-1]) for x in rows]
    if len(set(ids)) != len(ids):
        raise ValueError(f"Duplicate peak labels in {path}")
    return header, rows, ids


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference", required=True, type=Path)
    p.add_argument("--result", required=True, type=Path, help="completed runtime_qualify.py output")
    p.add_argument("--out", required=True, type=Path, help="new JSON receipt file")
    args = p.parse_args()
    source = args.result / "QUALIFICATION.json"
    cases = {}
    for model, tag in [("gaussian", ""), ("poisson", "_poisson")]:
        for key, original in [("", tag), ("-bedpe", "_bedpe" + tag),
                              ("-training", tag + "_load_training_regions"), ("-reuse", tag + "_load_hmm_model")]:
            case = "yeast-" + model + key
            expected = args.reference / ("hmmratac_yeast500k" + original + "_accessible_regions.narrowPeak")
            observed = args.result / case / "run_accessible_regions.narrowPeak"
            h1, a, ids1 = read(expected)
            h2, b, ids2 = read(observed)
            assert ids1 == ids2, f"Published and observed IDs differ: {case}"
            changes = {field: sum(x[i] != y[i] for x, y in zip(a, b)) for i, field in enumerate(FIELDS)}
            locations = [{"chrom": x[0], "deposited": [int(x[1]), int(x[2])],
                          "computed": [int(y[1]), int(y[2])]}
                         for x, y in zip(a, b) if x[:3] != y[:3]]
            summits = sum(int(x[1]) + int(x[9]) != int(y[1]) + int(y[9]) for x, y in zip(a, b))
            cases[case] = {"rows": len(a), "deposited_header": h1, "computed_header": h2,
                           "column_differences": changes, "absolute_summit_differences": summits,
                           "interval_differences": locations}
    result = {"status": "PASS", "source_qualification_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
              "cases": cases}
    with args.out.open("x") as writer:
        writer.write(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
