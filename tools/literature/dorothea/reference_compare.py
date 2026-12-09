#!/usr/bin/env python3
"""Compare ten packaged DoRothEA annotations against the native R objects on the P169 query."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path

QUERY_SHA = "b7befa3b82bd44949af0e664ad0e8d719eafa65948ec555140121d2732afa3f4"
SOURCES = {
    "human-global": ("dorothea_hs.rda", "fd7512dd18f0efcf01be210b652472bf750d70da5c91af12dab455919033f9b0",
                     "fdfc5928e0b46d8e0b28f77ce71796117234f912cd94eeb8d852ae674fca9d4f"),
    "human-pancancer": ("dorothea_hs_pancancer.rda", "e6ade834782802de1505fa0b3df95c5679c3f261e041de8ac1f4855594c0a780",
                        "f5b2151fcad41e9dbc9cf058c999d1c60a6a2b75ce2a33f0101964c58948cb52")
}


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def normalized(path):
    # Both tables are canonical unquoted TSV; normalize only CRLF record separators.
    return path.read_bytes().replace(b"\r\n", b"\n")


def rows(path):
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(args):
    if sha(args.jar) != args.jar_sha256 or sha(args.ledger) != QUERY_SHA:
        raise ValueError("Unexpected JAR or P169 resolution ledger")
    args.work.mkdir()
    reference = args.work / "R"
    subprocess.run(["Rscript", "--vanilla", Path(__file__).with_name("reference_query.R"),
                    args.resources, args.ledger, reference], check=True)
    records = []
    for context, (rda, original_sha, canonical_sha) in SOURCES.items():
        tsv = args.resources / (context + ".tsv")
        if sha(args.resources / rda) != original_sha or sha(tsv) != canonical_sha:
            raise ValueError(f"Unexpected {context} input")
        compressed = args.work / (context + ".tsv.gz")
        with compressed.open("xb") as handle:
            handle.write(gzip.compress(tsv.read_bytes(), mtime=0))
        for grade in "ABCDE":
            name = context + "-" + grade
            gold = reference / name
            result = args.work / name
            source = compressed if grade == "C" else tsv
            command = [args.java, "-Xmx1g", "-jar", args.jar, "dorothea", "annotate",
                       "--regulons", source, "--collection", context, "--genes", reference / "genes.tsv",
                       "--min-confidence", grade, "--out", result]
            completed = subprocess.run(command, capture_output=True, text=True)
            if completed.returncode:
                raise RuntimeError(f"{name} exited {completed.returncode}: {completed.stderr[-1000:]}")
            digests = {}
            for file in ("annotations.tsv", "query-summary.tsv", "confidence-counts.tsv"):
                actual = normalized(result / file)
                if actual != normalized(gold / file):
                    raise ValueError(f"{name}/{file}: ordered public CLI rows disagree with direct R")
                digests[file] = hashlib.sha256(actual).hexdigest()
            annotations = rows(result / "annotations.tsv")
            query = rows(result / "query-summary.tsv")
            if len(query) != 205 or len(rows(result / "confidence-counts.tsv")) != 5:
                raise ValueError(f"Incomplete query or confidence coverage: {name}")
            records.append(dict(collection=context, min_confidence=grade,
                                input_encoding="gzip" if grade == "C" else "plain",
                                reported=len(annotations), positive=sum(r["mor"] == "1" for r in annotations),
                                negative=sum(r["mor"] == "-1" for r in annotations),
                                overlap=dict(sorted(collections.Counter(r["query_overlap"] for r in annotations).items())),
                                query_status=dict(sorted(collections.Counter(r["status"] for r in query).items())),
                                sha256_lf=digests))
    invalid = args.work / "wrong-context"
    negative = subprocess.run([args.java, "-Xmx1g", "-jar", args.jar, "dorothea", "annotate", "--regulons",
                               args.resources / "human-global.tsv", "--collection", "human-pancancer",
                               "--genes", reference / "genes.tsv", "--min-confidence", "A", "--out", invalid],
                              capture_output=True, text=True)
    if (negative.returncode != 2 or (invalid / "annotations.tsv").exists()
            or "human-global" not in (invalid / "WARNINGS.md").read_text()):
        raise ValueError("Wrong canonical collection was not rejected cleanly")
    version = subprocess.check_output(["Rscript", "--vanilla", "-e", "cat(R.version.string)"], text=True)
    java = subprocess.run([args.java, "-version"], capture_output=True, text=True, check=True)
    return dict(source_package="dorothea 1.16.0 (Bioconductor 3.19)", controls="R objects via base R",
                jar_sha256=args.jar_sha256, r=version, java=(java.stderr or java.stdout).splitlines()[0],
                p169_query_ledger_sha256=QUERY_SHA, unique_resolved_genes=205,
                compared_files=3 * len(records), ordered_normalized_tables_identical=True,
                wrong_canonical_collection=dict(exit=negative.returncode, annotations_emitted=False,
                                                recovery_names_correct_collection=True), comparisons=records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("resources", "ledger", "jar", "work", "receipt"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--java", default="java")
    a = p.parse_args()
    receipt = run(a)
    with a.receipt.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(receipt, handle, indent=2)
        handle.write("\n")
