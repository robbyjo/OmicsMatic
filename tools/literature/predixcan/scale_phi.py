#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check all 7,247 synthetic columns of a model-width job and means grid."""
import argparse
from contextlib import closing
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import sqlite3
import subprocess
import sys


def require(ok, message):
    if not ok:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    java = shutil.which(args.java)
    if not java or not args.jar.is_file():
        print("SKIP3. Provide Java and the executable JAR with --java and --jar.", file=sys.stderr)
        return 3
    root = args.out.resolve()
    root.mkdir(parents=True)
    genes = [f"control{i:05d}" for i in range(7247)]
    base = [1 + (i % 16) / 4 for i in range(len(genes))]
    model = root / "weights.db"
    with closing(sqlite3.connect(model)) as db:
        db.execute("CREATE TABLE extra(gene TEXT, ordinal INTEGER)")
        db.execute("CREATE TABLE weights(gene TEXT, varID TEXT, weight REAL)")
        db.executemany("INSERT INTO extra VALUES (?,?)", ((g, i) for i, g in enumerate(genes)))
        db.executemany("INSERT INTO weights VALUES (?,?,?)", ((g, f'v{i}', 0.25) for i, g in enumerate(genes)))
        db.commit()
    original = hashlib.sha256(model.read_bytes()).digest()

    # Paired deviations give a known mean and sum of squared deviations for each column.
    lines = ["\t".join(str(x + d) for x in base) + "\n" for d in (-0.25, 0.25)]
    with gzip.open(root / "job.tsv.gz", "wt", encoding="ascii", newline="\n") as out:
        out.write("\t".join(genes) + "\n")
        out.writelines(lines * 500)
    with (root / "means.tsv").open("w", encoding="ascii", newline="\n") as out:
        out.write("sample_size\th2\t" + "\t".join(genes) + "\n")
        for n in (2000, 6000, 10000, 14000, 16000, 18000, 20000):
            for h in (0, 0.25, 0.5, 0.75, 1):
                y = (1 + (b - 1) * n * h / 16384 for b in base)
                out.write(f"{n}\t{h}\t" + "\t".join(map(str, y)) + "\n")

    result = {"synthetic_genes": len(genes), "heap_mib": 256, "job_replicates": 1000, "mean_settings": 35}
    se = 0.25 * math.sqrt(1000) / 999
    for method, options, expected in [
            ("job", ["--chi-table", "job.tsv.gz", "--sample-size", "100000", "--h2", "0.9"],
             [(b - 1 + 2 * se) / 90000 for b in base]),
            ("grid", ["--grid", "means.tsv"], [(b - 1) / 16384 for b in base])]:
        proc = subprocess.run([java, "-Xmx256m", "-jar", args.jar.resolve(), "predixcan", "estimate-phi",
                               "--method", method, *options, "--model", model, "--out", method],
                              cwd=root, timeout=300)
        if proc.returncode == 3:
            return 3
        proc.check_returncode()
        require(hashlib.sha256(model.read_bytes()).digest() == original, "Input model changed")
        with (root / method / "phi.tsv").open(encoding="utf8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        require([r["gene"] for r in rows] == genes, "Missing or reordered estimates")
        with closing(sqlite3.connect((root / method / "model.db").as_uri() + "?mode=ro", uri=True)) as db:
            data = db.execute("SELECT gene, phi FROM extra ORDER BY ordinal").fetchall()
            require(db.execute("SELECT COUNT(*) FROM weights").fetchone()[0] == len(genes), "Missing weights")
        require(data == [(r["gene"], float(r["phi"])) for r in rows], "Database disagrees with estimates")
        errors = [abs(y - x) for (_, y), x in zip(data, expected, strict=True)]
        require(all(e <= 1e-14 for e in errors), f"Unexpected {method} phi")
        result[method + "_max_absolute_error"] = max(errors)
    with (root / "scale.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, sqlite3.Error, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check requirements and use a new --out.", file=sys.stderr)
        sys.exit(2)
