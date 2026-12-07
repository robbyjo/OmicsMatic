"""Compare native GSA-MiXeR reports with the pinned Python formatter and the released workbook."""
import argparse
import ast
import collections
import hashlib
import json
from pathlib import Path
import subprocess
import sys

from openpyxl import load_workbook

FORMATTER_SHA = "10dd84ca05caca20330d9a2ab5230871e1c0920f91c1c7c829d51b217dd5b7ea"
STEM = "PGC_SCZ_0518_EUR"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def workbook(path):
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        tables = {}
        for sheet in book:
            rows = [list(row) for row in sheet.values]
            # Excel omits trailing blank cells and can store a right-aligned integer as a float.
            width = len(rows[0])
            tables[sheet.title] = [(r + [None] * width)[:width] for r in rows]
        return tables
    finally:
        book.close()


def compare(reference, result):
    assert reference.keys() == result.keys()
    summaries = {}
    for name, expected in reference.items():
        actual = result[name]
        assert expected[0] == actual[0], (name, "columns", expected[0], actual[0])
        identifiers = [row[0] for row in expected[1:]]
        assert len(identifiers) == len(set(identifiers)), (name, "ambiguous identifier")
        lookup = {row[0]: row for row in actual[1:]}
        assert set(identifiers) == set(lookup) and len(expected) == len(actual), (name, "membership", len(expected), len(actual))
        mismatches = []
        for row in expected[1:]:
            other = lookup[row[0]]
            for column, a, b in zip(expected[0], row, other):
                if a != b:
                    mismatches.append({"id": row[0], "column": column, "original": a, "native": b})
        summaries[name] = {
            "rows": len(expected) - 1, "columns": len(expected[0]), "data_cells": (len(expected)-1)*len(expected[0]),
            "order_disagreements": sum(x[0] != y[0] for x,y in zip(expected[1:],actual[1:])),
            "cell_disagreements": len(mismatches), "first_disagreements": mismatches[:10]
        }
    return summaries


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar","source","example","pruned","work","out"):
        parser.add_argument("--" + option, type=Path, required=True)
    a = parser.parse_args()
    assert sha(a.source) == FORMATTER_SHA
    a.work.mkdir(parents=True, exist_ok=False)
    prefix = (a.work / STEM).resolve()
    inputs = {}
    for suffix in ("_full.go_test_enrich.csv","_magma.gsa.out","_magma.step2.genes.out"):
        original = (a.example / (STEM + suffix)).resolve()
        Path(str(prefix) + suffix).symlink_to(original)
        inputs[suffix] = sha(original)
    cfg = {"out_prefix": str(prefix), "prunedoverlap_fname": str(a.pruned.resolve())}
    source = ast.parse(a.source.read_text())
    modified = []
    for node in source.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name):
            key = node.targets[0].id
            if key in cfg:
                node.value = ast.copy_location(ast.Constant(cfg[key]), node.value)
                modified.append(key)
    assert set(modified) == set(cfg) and len(modified) == 2
    exec(compile(source, str(a.source), "exec"), {"__name__":"__main__"})
    java = ["java","-jar",str(a.jar),"gsa-mixer","report","--enrichment",str(prefix)+"_full.go_test_enrich.csv",
            "--magma-sets",str(prefix)+"_magma.gsa.out","--magma-genes",str(prefix)+"_magma.step2.genes.out",
            "--pruned",str(a.pruned),"--out",str(a.work/"native")]
    with (a.work/"native.log").open("w") as log:
        subprocess.run(java, stdout=log, stderr=subprocess.STDOUT, check=True)
    original_file = Path(str(prefix)+"_SupplementaryTables.xlsx")
    native_file = a.work/"native"/"SupplementaryTables.xlsx"
    shipped_file = a.example/(STEM+"_SupplementaryTables.xlsx")
    original = workbook(original_file)
    native = workbook(native_file)
    fresh = compare(original, native)
    archived = compare(workbook(shipped_file), native)
    ok = all(v["cell_disagreements"] == v["order_disagreements"] == 0 for x in (fresh, archived) for v in x.values())
    report = dict(status="PASS" if ok else "DIFFERENCES", release="v2.1.1", formatter_sha256=FORMATTER_SHA,
                  changed_source_assignments=modified, jar_sha256=sha(a.jar), input_sha256=inputs,
                  pruned_sha256=sha(a.pruned), released_workbook_sha256=sha(shipped_file),
                  regenerated_original_vs_java=fresh, released_workbook_vs_java=archived)
    a.out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report,indent=2))
    return int(not ok)


if __name__ == "__main__":
    sys.exit(main())
