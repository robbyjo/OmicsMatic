"""Compare packaged GSA-MiXeR paper selections with an independent Decimal implementation."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess


GROUPS = {
    "regional-GOA": "STUDY-REGIONAL-SELECT-INPUT.tsv",
    "exploratory": "STUDY-EXPLORATORY-INPUT.tsv",
    "conservative-unassessed": "STUDY-CONSERVATIVE-INPUT.tsv",
    "conservative-GO-example-denominator": "STUDY-GO-CONDITIONAL-INPUT.tsv",
}
FLAGS = ["positive_aic", "exploratory", "magma_prefilter", "magma_enriched", "intersection"]


def load(path):
    with path.open() as raw:
        return list(csv.DictReader(raw, delimiter="\t"))


def key(x):
    return x["trait"], x["collection"], x["set"]


def flag(value):
    return "" if value is None else str(value).lower()


def expected(row):
    aic = Decimal(row["mixer_aic"]) > 0 if row["mixer_aic"] else None
    enrich = Decimal(row["enrich"]) > 1
    magma = None
    if row["magma_p"] and row["tested_sets"]:
        magma = Decimal(row["magma_p"]) < Decimal("0.05") / int(row["tested_sets"])
    return [aic, None if aic is None else aic and enrich, magma,
            None if magma is None else magma and enrich,
            None if magma is None or aic is None else magma and aic and enrich]


def main(args):
    with args.jar.open("rb") as raw:
        sha = hashlib.file_digest(raw, "sha256").hexdigest()
    if sha != args.sha256:
        raise ValueError("Unexpected executable JAR")
    receipt = {}
    args.out.mkdir(exist_ok=True, parents=True)
    for label, name in GROUPS.items():
        table = args.tables / name
        direct = load(table)
        out = args.out / label
        subprocess.run([args.java, "-jar", str(args.jar), "gsa-mixer", "select", "--enrichment", str(table),
                        "--out", str(out)], check=True)
        native = {key(x): x for x in load(out / "decisions.tsv")}
        counts = Counter()
        missing = Counter()
        selected = {x: set() for x in FLAGS}
        if set(native) != {key(x) for x in direct}:
            raise ValueError("Changed row identity")
        for row in direct:
            for column, wanted in zip(FLAGS, expected(row)):
                got = native[key(row)][column]
                if got != flag(wanted):
                    raise ValueError(f"Difference for {key(row)} {column}: {got!r}")
                if wanted is True:
                    counts[column] += 1
                    selected[column].add(key(row))
                elif wanted is None:
                    missing[column] += 1
        for column in FLAGS:
            saved = {key(x) for x in load(out / (column.replace("_", "-") + ".tsv"))}
            if saved != selected[column]:
                raise ValueError(f"Selection file differs: {column}")
        receipt[label] = {"rows": len(direct), "decisions_compared": len(direct) * len(FLAGS),
                          "selected": {k: counts[k] for k in FLAGS}, "unassessed": {k: missing[k] for k in FLAGS},
                          "input_sha256": hashlib.sha256(table.read_bytes()).hexdigest()}
    args.receipt.write_text(json.dumps({"status": "PASS", "jar_sha256": sha, "comparisons": receipt}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("jar", "tables", "out", "receipt"):
        parser.add_argument("--" + k, required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--sha256", required=True)
    main(parser.parse_args())
