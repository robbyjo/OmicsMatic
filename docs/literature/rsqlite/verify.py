#!/usr/bin/env python3
"""Rebuild the complete R015 AMY/caudate MODULE model and compare with SQLite and RSQLite."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
from contextlib import closing

MODEL = "20c00e5d01f6aad22d8fc5bf4943ff4efa5f155e9c99d72f1b97351fd7983d38"
COUNTS = {"extra": 1079, "weights": 215008}
KEYS = {"extra": "gene", "weights": "gene, varID"}
INDEXES = {"weights_rsid", "weights_gene", "weights_rsid_gene", "gene_model_summary"}


def require(ok, detail):
    if not ok:
        raise RuntimeError(detail)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1 << 20), b""):
            digest.update(part)
    return digest.hexdigest()


def read_only(path):
    db = sqlite3.connect(path.as_uri() + "?mode=ro", uri=True)
    db.execute("PRAGMA temp_store=MEMORY")
    return closing(db)


def schema(db):
    require(list(db.execute("PRAGMA integrity_check")) == [("ok",)], "SQLite integrity check failed")
    objects = list(db.execute("SELECT type,name,tbl_name FROM sqlite_schema ORDER BY type,name"))
    require(sorted((kind, name) for kind, name, _ in objects) ==
            sorted([("table", t) for t in COUNTS] + [("index", i) for i in INDEXES]), "schema objects")
    result = {"objects": objects}
    for t in COUNTS:
        result[t] = {
            "columns": list(db.execute(f"PRAGMA table_xinfo({t})")),
            "foreign_keys": list(db.execute(f"PRAGMA foreign_key_list({t})")),
            "indexes": sorted(r[1:] for r in db.execute(f"PRAGMA index_list({t})")),
        }
    for i in sorted(INDEXES):
        result[i] = list(db.execute(f"PRAGMA index_xinfo({i})"))
    return result


def export(db, work):
    for table in COUNTS:
        cursor = db.execute(f"SELECT * FROM {table} ORDER BY rowid")
        with (work / (table + ".tsv")).open("w", encoding="utf-8", newline="") as target:
            tsv = csv.writer(target, delimiter="\t", lineterminator="\n")
            tsv.writerow([c[0] for c in cursor.description])
            for row in cursor:
                # 17 significant decimal digits round-trip every finite SQLite binary64.
                tsv.writerow("NA" if x is None else format(x, ".17g") if isinstance(x, float)
                             else x for x in row)


def typed(row):
    return [(type(x).__name__, x.hex() if isinstance(x, float) else x) for x in row]


def compare(source, rebuilt):
    original_schema = schema(source)
    require(original_schema == schema(rebuilt), "column declarations, keys or indexes differ")
    audit = {}
    for table, count in COUNTS.items():
        keys = KEYS[table]
        ordered = f"SELECT rowid, * FROM {table} ORDER BY rowid"
        key_query = f"SELECT {keys}, COUNT(*) FROM {table} GROUP BY {keys} ORDER BY {keys}"
        for query, label in ((ordered, "rows"), (key_query, "keys")):
            n = 0
            for n, (a, b) in enumerate(itertools.zip_longest(source.execute(query), rebuilt.execute(query)), 1):
                require(a is not None and b is not None and typed(a) == typed(b),
                        f"{table} {label} differ at {n}")
                if label == "keys":
                    require(a[-1] == 1 and None not in a, f"Invalid {table} key at {n}")
            require(n == count, f"{table} {label} count {n}")
        audit[table] = {"rows": count, "unique_keys": count, "key_fields": keys}
    return {"tables": audit, "schema": original_schema}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("model", "jar", "work", "receipt"):
        parser.add_argument("--" + arg, required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    require(not args.receipt.exists(), "Use a fresh --receipt")
    model, jar = args.model.resolve(strict=True), args.jar.resolve(strict=True)
    require(sha(model) == MODEL, "Supply the exact released MODULE_AMY_network_caudate.db")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    verifier = Path(__file__).resolve()
    reference = verifier.with_name("reference.R")
    report = dict(jar_sha256=sha(jar), model_sha256=MODEL, verifier_sha256=sha(verifier),
                  reference_sha256=sha(reference), paper_rsqlite_version="2.4.7",
                  python_sqlite=sqlite3.sqlite_version)
    env = dict(os.environ, TEMP=str(work), TMP=str(work), TMPDIR=str(work), LANGUAGE="en", LC_ALL="C")

    def invoke(name, weights, expected):
        out = work / name
        cmd = [args.java, "-jar", jar, "rsqlite", "module", "--extra", work / "extra.tsv",
               "--weights", work / weights, "--out", out, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, cwd=work, env=env, capture_output=True, timeout=300)
        log = proc.stderr.decode(errors="replace")
        require(proc.returncode == expected, f"{name} exited {proc.returncode}: {log[-1800:]}")
        status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["exit_code"] == expected, name)
        if expected:
            tag = "SKIP3" if expected == 3 else "FAIL2"
            require(tag in log and tag in (out / "WARNINGS.md").read_text(encoding="utf-8"),
                    "missing " + tag)
            require(not list(out.rglob("model.db*")), "partial database after " + tag)
        else:
            require(status["status"] == "completed", "Unexpected warning on complete published input")
        return out / "model.db"

    with read_only(model) as source:
        export(source, work)
        built = invoke("rebuilt", "weights.tsv", 0)
        with read_only(built) as target:
            report.update(compare(source, target))
    with (work / "weights.tsv").open(encoding="utf-8") as full:
        (work / "short.tsv").write_text(full.readline() + full.readline(), encoding="utf-8")
    invoke("invalid", "short.tsv", 2)
    invoke("absent", "missing.tsv", 3)
    versions = work / "versions.txt"
    result = subprocess.run([args.rscript, "--vanilla", reference, model, built, versions],
                            cwd=work, env=env, capture_output=True, timeout=180)
    if result.stderr:
        print(result.stderr.decode(errors="replace").strip(), file=sys.stderr)
    require(result.returncode == 0, "RSQLite comparison failed. Check Rscript, DBI and RSQLite.")
    report.update(dict(line.split("=", 1) for line in versions.read_text().splitlines()))
    if report["rsqlite_version"] != report["paper_rsqlite_version"]:
        print(f"WARNING. RSQLite {report['rsqlite_version']} read both models. "
              "The paper used 2.4.7. This check establishes read compatibility only.", file=sys.stderr)
    report["exit_codes"] = [0, 2, 3]
    report["rebuilt_sha256"] = sha(built)
    require(sha(model) == MODEL and sha(jar) == report["jar_sha256"], "input changed during check")
    args.receipt.parent.mkdir(parents=True, exist_ok=True)
    with args.receipt.open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")
    print(json.dumps({k: v for k, v in report.items() if k != "schema"}, sort_keys=True))


if __name__ == "__main__":
    main()
