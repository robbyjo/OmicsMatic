"""Check the packaged native CLI against independent ADMIXTOOLS2 R expectations."""
import argparse
import csv
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def depths(path):
    records = rows(path)
    indexed = {row["pop"]: int(row["nadmix"]) for row in records}
    if len(records) != len(indexed):
        raise ValueError(f"Duplicate population in {path}")
    return indexed


def check(case, jar, source, output):
    label = case["case"]
    oracle = source / label
    dest = output / label
    run = subprocess.run(["java", "-Xmx192m", "-jar", str(jar), "admixtools2",
                          "graph-constraints", "--graph", str(oracle / "graph.tsv"),
                          "--admix-constraints", str(oracle / "bounds.tsv"), "--out", str(dest)],
                         capture_output=True, text=True, check=False)
    if run.returncode:
        raise ValueError(f"{label}: native exit {run.returncode}: {run.stderr}")
    expected = depths(oracle / "depths.tsv")
    actual = depths(dest / "results.tsv")
    result = json.loads((dest / "constraints.json").read_text())
    expected_bool = case["satisfies"] == "TRUE"
    unknown = int(case["unmatched"])
    if (expected != actual or len(expected) != int(case["leaves"]) or
            expected_bool != result["satisfies_numadmix"] or unknown != result["unmatched"]):
        raise ValueError(f"{label}: mismatch between native and historical R results")
    checks = rows(dest / "constraint-checks.tsv")
    if unknown and ("No leaf named" not in run.stderr or
                    sum(row["status"] == "unmatched" for row in checks) != unknown):
        raise ValueError(f"{label}: missing unmatched-tip warning")
    return {"case": label, "edges": int(case["edges"]), "leaves": len(actual),
            "max_depth": max(actual.values()), "satisfied": expected_bool,
            "unmatched_constraints": unknown}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("oracle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    source = args.oracle.resolve(strict=True)
    args.output.mkdir(exist_ok=False)
    cases = rows(source / "cases.tsv")
    if not cases or len({case["case"] for case in cases}) != len(cases):
        raise ValueError("An oracle must provide unique graph cases")
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        checked = list(pool.map(lambda c: check(c, jar, source, args.output), cases))
    digest = hashlib.sha256()
    with jar.open("rb") as artifact:
        for block in iter(lambda: artifact.read(1 << 20), b""):
            digest.update(block)
    report = {"jar_sha256": digest.hexdigest(), "graphs": len(checked),
              "leaf_depths_compared": sum(c["leaves"] for c in checked),
              "satisfied": sum(c["satisfied"] for c in checked),
              "unsatisfied": sum(not c["satisfied"] for c in checked),
              "unknown_constraints_reported": sum(c["unmatched_constraints"] for c in checked),
              "cases": checked}
    (args.output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
