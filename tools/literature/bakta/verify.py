# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java counts with five Bakta v1.8.1 report expressions on synthetic rows.

Only report formatting and counting are exercised. No upstream module imports,
annotation calls, reference databases or biological inputs are required.
"""
from __future__ import annotations

import argparse
import ast
import csv
import gzip
import hashlib
import json
import logging
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace


# https://github.com/oschwengers/bakta/tree/v1.8.1/bakta (tsv.py is in io/)
PINS = {
    "main.py": "528cc6f93a4bdc1b720dfad23e8611c34cb256a5b41266dd566440f081aa34c1",
    "constants.py": "384bd3d7ebfeb4d7957bb2cbc9b108318adc3db4ded5ac3c32a213136830589c",
    "tsv.py": "a25790baf9070fe5050e57c9d5dd7f23302666297e419cacfbdfb4dc909ca0f9",
}
LABELS = {"tRNA": "tRNAs", "tmRNA": "tmRNAs", "rRNA": "rRNAs",
          "ncRNA": "ncRNAs", "ncRNA-region": "ncRNA regions"}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def report_code(refs):
    """Compile only the pinned write_tsv function and five report f-strings."""
    trees = {}
    for name, pin in PINS.items():
        data = (refs/name).read_bytes()
        require(hashlib.sha256(data).hexdigest() == pin, f"Restore pinned {name}")
        trees[name] = ast.parse(data, filename=name)

    names = {"FEATURE_T_RNA", "FEATURE_TM_RNA", "FEATURE_R_RNA", "FEATURE_NC_RNA",
             "FEATURE_NC_RNA_REGION", "FEATURE_GAP", "BAKTA_DOI", "BAKTA_URL"}
    values = {node.targets[0].id: ast.literal_eval(node.value)
              for node in trees["constants.py"].body
              if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name)
              and node.targets[0].id in names}
    require(values.keys() == names, "Check report constants")
    bc = SimpleNamespace(**values)
    writer, = [n for n in trees["tsv.py"].body if isinstance(n, ast.FunctionDef) and n.name == "write_tsv"]
    namespace = dict(__builtins__={"str": str, "sorted": sorted}, bc=bc, log=logging.getLogger("report"),
                     bakta=SimpleNamespace(__version__="1.8.1"),
                     cfg=SimpleNamespace(db_info=dict(major=5, minor=0, type="full")))
    exec(compile(ast.Module(body=[writer], type_ignores=[]), "tsv.py", "exec"), namespace)

    expressions = {}
    for node in ast.walk(trees["main.py"]):
        if not (isinstance(node, ast.Call) and ast.unparse(node.func) == "fh_out.write"
                and len(node.args) == 1 and isinstance(node.args[0], ast.JoinedStr)):
            continue
        expr = node.args[0]
        prefix = expr.values[0]
        if isinstance(prefix, ast.Constant) and prefix.value in {s + ": " for s in LABELS.values()}:
            key = prefix.value[:-2]
            require(key not in expressions, f"Duplicate upstream expression {key}")
            expressions[key] = compile(ast.Expression(expr), "main.py", "eval")
    require(set(expressions) == set(LABELS.values()), "Check the five upstream report expressions")

    def summary(records):
        env = dict(__builtins__={"len": len}, bc=bc, features=records)
        return "".join(eval(expressions[k], env) for k in LABELS.values())

    return namespace["write_tsv"], summary


def control(args, name, codes, writer, summary, compressed=False):
    rows = [dict(contig="rowset", start=10*i+1, stop=10*i+5, strand="+", type=code,
                 locus=f"R_{i:05d}", gene="" if i % 2 == 0 else "repeated",
                 product="label", pseudo=i % 3 == 0) for i, code in enumerate(codes)]
    table = args.work/(name+".tsv")
    writer([{"id": "rowset"}], {"rowset": rows}, table)
    text = table.read_text(encoding="utf-8")
    require(len(text.splitlines()) == len(rows)+6 and "(pseudo) label" in text, "Check report serialization")
    if compressed:
        table = table.with_suffix(".tsv.gz")
        table.write_bytes(gzip.compress(text.encode(), mtime=0))
    body = summary(rows)
    report = args.work/(name+".txt")
    report.write_text("Annotation:\n" + body + "\nBakta:\nSoftware: v1.8.1\nDatabase: v5.0, full\n",
                      encoding="utf-8")
    numbers = {label: int(value) for label, value in (s.split(": ") for s in body.splitlines())}
    expected = {k: numbers[v] for k, v in LABELS.items()}
    require(all(expected[k] == codes.count(k) for k in LABELS), f"Unexpected upstream totals for {name}")
    return table, report, expected


def execute(args, name, table, summary, code):
    out = args.work/name
    result = subprocess.run([args.java, "-jar", args.jar, "checkm2", "bakta-counts",
                             "--input", table, "--summary", summary, "--out", out],
                            cwd=args.work, capture_output=True, timeout=90)
    require(result.returncode == code, f"{name}: expected {code}, got {result.returncode}, {result.stderr[-400:]}")
    output = out/"counts.tsv"
    if code:
        marker = "FAIL2" if code == 2 else "SKIP3"
        require(not output.exists() and (out/"WARNINGS.md").is_file()
                and marker in (out/"WARNINGS.md").read_text(encoding="utf-8"),
                f"{name}: incorrect failure handling")
        return result.returncode
    require(output.is_file(), f"{name}: missing counts.tsv")
    return output


def verify(args):
    writer, summary = report_code(args.refs)
    jar = sha(args.jar)
    args.work.mkdir(parents=True)
    cases = {}
    for name, codes, compressed in [
            ("mixed", ["CDS", "rRNA", "tRNA", "tmRNA", "ncRNA", "ncRNA-region", "tRNA",
                       "rRNA", "rRNA", "ncRNA", "ncRNA", "ncRNA", "CDS"], False),
            ("compressed", ["tRNA", "rRNA", "ncRNA-region", "CDS"]*23 + ["tmRNA"]*2, True),
            ("zeros", ["CDS"]*3, False)]:
        table, report, expected = control(args, name, codes, writer, summary, compressed)
        output = execute(args, name, table, report, 0)
        with output.open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            require(reader.fieldnames == ["type", "observed", "reported", "match"], "Check count columns")
            actual = list(reader)
        require([r["type"] for r in actual] == list(LABELS), f"{name}: incorrect classes or order")
        for row in actual:
            count = str(expected[row["type"]])
            require(None not in row and row["observed"] == row["reported"] == count and row["match"] == "true",
                    f"{name}: unexpected count {row}")
        cases[name] = dict(rows=len(codes), counts=expected, numeric_checks=2*len(actual),
                           output_sha256=sha(output))

    mixed = args.work/"mixed.tsv"
    report = args.work/"mixed.txt"
    invalid = args.work/"invalid.tsv"
    invalid.write_bytes(mixed.read_bytes()+b"broken\trow\n")
    negative = dict(mismatch=execute(args, "mismatch", mixed, args.work/"zeros.txt", 2),
                    malformed=execute(args, "malformed", invalid, report, 2),
                    missing=execute(args, "missing", args.work/"absent.tsv", report, 3))
    require(sha(args.jar) == jar, "JAR changed during validation")
    result = dict(jar_sha256=jar, verifier_sha256=sha(Path(__file__)), source_sha256=PINS,
                  scope="Five Bakta 1.8.1 RNA summary counts on synthetic rows only",
                  rows=sum(c["rows"] for c in cases.values()),
                  numeric_checks=sum(c["numeric_checks"] for c in cases.values()), cases=cases, negative=negative)
    (args.work/"comparison.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(result["rows"], "synthetic rows,", result["numeric_checks"], "count comparisons")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "work", "refs"):
        parser.add_argument("--"+option, type=lambda p: Path(p).resolve(), required=True)
    try:
        verify(parser.parse_args())
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the report code and JAR and use a fresh work directory.", file=sys.stderr)
        sys.exit(2)
