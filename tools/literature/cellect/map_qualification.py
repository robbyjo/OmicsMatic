"""Compare every released CELLEX score and mapping decision with the packaged P192 outputs."""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path


def digest(path):
    checksum = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def compare_table(source, actual, delimiter):
    with source.open(encoding="utf-8", newline="") as left, actual.open(encoding="utf-8", newline="") as right:
        expected = csv.reader(left, delimiter=delimiter)
        output = csv.reader(right, delimiter=delimiter)
        header = next(expected)
        if header != next(output):
            raise ValueError("Column labels differ in " + actual.name)
        count = 0
        for count, row in enumerate(expected, 1):
            if len(row) != len(header) or row != next(output, None):
                raise ValueError(f"{actual.name} differs on data row {count}")
        if next(output, None) is not None:
            raise ValueError("Extra rows in " + actual.name)
    return dict(data_rows=count, columns=len(header), all_fields_identical=True,
                source_bytes_sha256=digest(source), java_bytes_sha256=digest(actual))


def compare(prepared, runs, jar):
    cohorts = {}
    for cohort in ("KOBS", "CRYO", "RYSA"):
        actual = runs / ("final-map-" + cohort) / "results"
        matrices = {}
        for suffix, filename, delimiter in (("esmu.csv", "specificity.csv", ","),
                                             ("crosswalk.tsv", "crosswalk.tsv", "\t")):
            matrices[filename] = compare_table(prepared / (cohort + "." + suffix), actual / filename, delimiter)
        direct = json.loads((prepared / (cohort + ".crosswalk.json")).read_bytes())
        observed = json.loads((actual / "run.json").read_bytes())
        keys = ("included", "excluded", "specificity_rows", "policy_counts")
        if any(observed[key] != direct[key] for key in keys):
            raise ValueError("Mapping reason counts differ for " + cohort)
        cohorts[cohort] = dict(matrices=matrices, source_rows=observed["specificity_rows"],
                               included=observed["included"], excluded=observed["excluded"],
                               policy_counts=observed["policy_counts"])
    return dict(jar_sha256=digest(jar), cohorts=cohorts,
                decision_policy="Exact case-sensitive symbols or an existing autosomal Ensembl ID. All ambiguous symbols and shared targets are retained in the audit and excluded from the matrix.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepared", type=Path, required=True, help="Independent study_specificity.py outputs")
    parser.add_argument("--runs", type=Path, required=True, help="Contains final-map-{KOBS,CRYO,RYSA} CLI output directories")
    parser.add_argument("--jar", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(compare(args.prepared, args.runs, args.jar), indent=2))
