"""Check published cluster summaries and score accuracy without participant-level inputs."""
import argparse
import csv
import hashlib
import io
import json
import math
from collections import Counter
from pathlib import Path
from statistics import median
import subprocess
import urllib.request

import openpyxl

SOURCES = {
    "R033": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx",
        "bytes": 985012,
        "sha256": "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"
    },
    "R040": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx",
        "bytes": 3236225,
        "sha256": "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c"
    }
}


def download(label, local):
    src = SOURCES[label]
    if local:
        raw = (local / src["url"].rsplit("/", 1)[1]).read_bytes()
    else:
        with urllib.request.urlopen(src["url"], timeout=120) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != src["sha256"]:
        raise ValueError(f"{label} workbook changed")
    return openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)


def profiles(book, args):
    assigned = list(book["ST6"].values)[4:1293]
    counts = Counter(row[4] for row in assigned)
    reported = {r[0]: r[1] for r in list(book["ST9"].values)[3:11]}
    if len({r[2] for r in assigned}) != 1289 or counts != reported:
        raise ValueError("Tables 6 and 9 disagree")
    distances = [float(r[5]) for r in assigned]
    if not all(math.isfinite(d) and d >= 0 for d in distances):
        raise ValueError("Invalid centroid distance")
    # Separate exploratory PCA on aggregate coefficients. Each cluster is one row.
    t = list(book["ST7"].values)
    labels = [t[2][i] for i in range(3,27,3)]
    names = [r[1] for r in t[4:41]]
    if set(labels) != set(counts) or len(set(names)) != 37:
        raise ValueError("Unexpected trait columns")
    infile = args.out / "profiles.tsv"
    with infile.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", *names])
        for j, label in enumerate(labels):
            writer.writerow([label] + [float(r[3+3*j]) for r in t[4:41]])
    folder = args.out / "profiles"
    subprocess.run([args.java, "-jar", args.jar, "study-stats", "factoextra", "--input", infile,
                    "--out", folder, "--rscript", args.rscript, "--no-log", "--no-config"], check=True)
    with (folder / "results.tsv").open(encoding="utf-8") as f:
        if [r["id"] for r in csv.DictReader(f, delimiter="\t")] != labels:
            raise ValueError("PCA row labels changed")
    with (folder / "variance.tsv").open(encoding="utf-8") as f:
        eigenvalues = [float(r[1]) for r in list(csv.reader(f, delimiter="\t"))[1:]]
    if len(eigenvalues) != 8 or abs(sum(eigenvalues)-37)>1e-8:
        raise ValueError("Unexpected standardized PCA variance")
    return dict(rows=len(assigned), table_9_counts=dict(counts), median_distance=median(distances),
                table_7_traits=len(names), aggregate_pca_eigenvalues=eigenvalues,
                first_two_fraction=sum(eigenvalues[:2])/37,
                scope="Independent cluster-level summary. Variant-level z-scores are not included in Table 7.")


def scores(book):
    table = list(book["TableS25"].values)
    if "permutation" not in table[3][8] or "baseline" not in table[3][12]:
        raise ValueError("Unexpected Table S25 columns")
    result = {}
    for group in ("within-population", "cross-population"):
        selected = [r for r in table[4:24] if r[0] == group]
        gains = [float(r[11])-float(r[12]) for r in selected]
        result[group] = dict(rows=len(selected), higher=sum(g>0 for g in gains), tied=gains.count(0),
                             median_r2_difference=median(gains),
                             permutation_fdr_below_005=sum(float(r[9])<.05 for r in selected))
    if sum(r["rows"] for r in result.values()) != 20:
        raise ValueError("Unexpected study row count")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--rscript", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--local", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    report = {"sources": SOURCES, "R033": profiles(download("R033", args.local), args),
              "R040_published_rows": scores(download("R040", args.local))}
    (args.out / "tables.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
