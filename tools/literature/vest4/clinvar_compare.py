#!/usr/bin/env python3
"""Validate OmicsMatic ranking using scikit-learn on the frozen public frequency table."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sklearn
from sklearn.metrics import average_precision_score, roc_auc_score

def compare(histogram, jar, work):
    work.mkdir(exist_ok=False)
    grouped = defaultdict(list)
    with histogram.open() as h, (work/"input.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", "label", "raw_score_max"])
        for r in csv.DictReader(h, delimiter="\t"):
            gene, label, score, n = r["gene"], int(r["class"]), float(r["raw_score_max"]), int(r["allele_count"])
            if n <= 0 or label not in (0,1) or not 0 <= score <= 1:
                raise ValueError("Invalid histogram")
            grouped[gene].append((label, score, n))
            for _ in range(n):
                writer.writerow([gene, label, score])
    base = ["java", "-jar", str(jar), "vest4", "benchmark", "--score", "raw_score_max",
            "--label", "label", "--input", str(work/"input.tsv"), "--no-config"]
    rows = {}
    for name, args in (("by-gene", ["--group","gene"]), ("pooled", [])):
        dest = work/name
        subprocess.run(base + ["--out",str(dest)] + args, check=True)
        with (dest/"metrics.tsv").open() as f:
            rows.update({r["group"]:r for r in csv.DictReader(f, delimiter="\t")})
    grouped["all"] = [r for rows in list(grouped.values()) for r in rows]
    if set(rows) != set(grouped):
        raise AssertionError("Missing gene or pooled result")
    metrics = {}
    for name, records in grouped.items():
        labels, scores, weights = zip(*records)
        ap = float(average_precision_score(labels, scores, sample_weight=weights))
        auc = float(roc_auc_score(labels, scores, sample_weight=weights))
        counts = Counter()
        for label, _, weight in records:
            counts[label] += weight
        row = rows[name]
        delta = max(abs(float(row["average_precision"]) - ap), abs(float(row["roc_auc"]) - auc))
        if delta > 2e-14 or (int(row["positives"]), int(row["negatives"]), int(row["missing_units"])) != (counts[1], counts[0], 0):
            raise AssertionError(f"Metrics disagree for {name}")
        metrics[name] = dict(positives=counts[1], negatives=counts[0], average_precision=ap, roc_auc=auc, max_abs_error=delta)
    report = {"scope":"Descriptive, ascertained human public variant panel; transcript maxima and unanimous classified RCV records in the May 2025 ClinVar snapshot. No out-of-sample accuracy claim.",
              "sklearn":sklearn.__version__, "jar_sha256":hashlib.file_digest(jar.open("rb"),"sha256").hexdigest(),
              "histogram_sha256":hashlib.sha256(histogram.read_bytes()).hexdigest(), "group_metrics":metrics}
    (work/"CLINVAR-COMPARISON.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(metrics))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("histogram", "jar", "work"):
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    compare(args.histogram,args.jar,args.work)
