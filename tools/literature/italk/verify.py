"""Verify native iTALK operations on the released human reference and P167 demo."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import urllib.request

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from spyrrow_reference import DATABASE, SHA256, read_pairs, tsv
from spyrrow_sources import write_italk


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(p):
    with p.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def read(p):
    with p.open(encoding="utf-8", newline="") as src:
        return list(csv.reader(src, delimiter="\t"))


def database(directory, refs):
    with (directory / "quoted.tsv").open(encoding="utf-8", newline="") as f:
        original = list(csv.DictReader(f, delimiter="\t"))
    path = directory / "italk.tsv"
    write_italk(original, path)
    check(sha(path) == "6be3cfe27b02351b09c8e5446559a882b6e80efe0637bfe203fd9be56fa64889",
          "The six-field iTALK table differs from the verified export")
    combined = read_pairs((refs / DATABASE).read_bytes(), SHA256, 4028)
    (directory / "spyrrow.tsv").write_bytes(tsv(combined))
    complete = [(i, r["Ligand.ApprovedSymbol"], r["Receptor.ApprovedSymbol"], r["Classification"])
                for i, r in enumerate(original, 1)
                if "NA" not in (r["Ligand.ApprovedSymbol"], r["Receptor.ApprovedSymbol"])]
    index = defaultdict(list)
    for _, l, r, kind in complete:
        index[l, r].append(kind)
    check((len(original), len(complete), len(index), len(set(combined)), len(set(combined) & index.keys()))
          == (2649, 2632, 2575, 4026, 2572), "Reference input counts")
    return complete, index, combined


def reference(directory, run, complete, index, study):
    result = {}
    for case, panel in [("standalone", None), ("all", None), ("demo", "demo-panel"), ("selected", "panel")]:
        opts = ["--database", directory / "italk.tsv"]
        candidates = list(index) if case == "standalone" else study
        if case != "standalone":
            opts.extend(["--study", directory / "spyrrow.tsv"])
        genes = set()
        if panel:
            path = directory / (panel + ".tsv")
            genes = {g for g, in read(path)[1:]}
            opts.extend(["--panel", path])
        dest = run(case, "reference", opts)
        retained = [k for k in candidates if not panel or set(k) <= genes]
        check((dest / "interactions.tsv").read_bytes() == tsv(retained), case + " ordered interaction rows")
        tested, kept = set(candidates), set(retained)
        audit = read(dest / "audit.tsv")
        check(audit[0] == "row ligand receptor italk_rows classes retained".split(), "Audit columns")
        for i, (k, actual) in enumerate(zip(candidates, audit[1:], strict=True), 1):
            types = index.get(k, [])
            check(actual == [str(i), *k, str(len(types)), "|".join(sorted(set(types))), str(int(k in kept))],
                  (case, "audit", i))
        db = read(dest / "database.tsv")
        check(db[0] == "database_row ligand receptor class in_input retained".split(), "Source columns")
        for (i, l, r, kind), actual in zip(complete, db[1:], strict=True):
            check(actual == [str(i), l, r, kind, str(int((l, r) in tested)), str(int((l, r) in kept))],
                  (case, "database", i))
        if case == "selected":
            observed = read(directory / "published.tsv")
            check(observed == read(dest / "interactions.tsv") and len(retained) == 728,
                  "Ordered published P167 interaction axes")
        result[case] = dict(input_rows=len(candidates), panel_size=len(genes), retained=len(retained),
                            distinct_retained=len(kept), matched_distinct=len(kept & index.keys()),
                            absent_distinct=len(kept - index.keys()), database_rows=len(complete))
    return result


def compare(actual, source):
    x, y = read(actual), read(source)
    check(x[0] == y[0] and len(x) == len(y), (source.name, "header or row count", len(x), len(y)))
    error = 0.0
    for i, (row, expected) in enumerate(zip(x[1:], y[1:], strict=True), 1):
        for key, val, ref in zip(x[0], row, expected, strict=True):
            if key.endswith(("exprs", "logFC", "q.value")):
                error = max(error, abs(float(val) - float(ref)))
                check(math.isclose(float(val), float(ref), rel_tol=1e-12, abs_tol=1e-12),
                      (source.name, i, key, "numeric difference"))
            else:
                check(val == ref, (source.name, i, key, "identity or order mismatch"))
    return dict(rows=len(x) - 1, max_abs_error=error)


def expressions(root, run):
    results = {}
    for stat, percent in [("mean", "50"), ("median", "21")]:
        dest = run(stat, "top", ["--input", root / "cells.tsv", "--stat", stat, "--percent", percent])
        results[stat] = compare(dest / "genes.tsv", root / (stat + ".tsv"))
    for kind in ["mean", "deg"]:
        for name in ["cytokine", "checkpoint", "growth factor", "other"]:
            tag = kind + "-" + name.replace(" ", "-")
            opts = ["--database", root / "italk.tsv", "--kind", kind, "--class", name]
            if kind == "mean":
                opts += ["--input", root / "mean" / "genes.tsv"]
            else:
                opts += ["--input", root / "first.tsv", "--other", root / "second.tsv"]
            result = run(tag, "find", opts)
            results[tag] = compare(result / "matches.tsv", root / (tag + ".tsv"))
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path, help="New aggregate JSON report")
    p.add_argument("--refs", type=Path, help="Local folder with all seven pinned files")
    p.add_argument("--examples", type=Path, help="New private folder for example inputs")
    args = p.parse_args()
    pins = json.loads((HERE / "references.json").read_text(encoding="utf-8"))
    jar = args.jar.resolve(strict=True)
    report = dict(jar_sha256=sha(jar), references=pins, products={})
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        refs = args.refs.resolve() if args.refs else root
        for name, pin in pins.items():
            if not args.refs:
                with urllib.request.urlopen(pin["url"], timeout=150) as response:
                    (refs / name).write_bytes(response.read(pin["bytes"] + 1))
            check((refs / name).stat().st_size == pin["bytes"] and sha(refs / name) == pin["sha256"],
                  "Restore pinned file " + name)
        proc = subprocess.run([args.rscript, "--vanilla", HERE / "compare.R", refs, root],
                              cwd=root, capture_output=True, timeout=600)
        check(proc.returncode == 0, proc.stderr[-900:])
        report["packages"] = proc.stdout.decode().split()
        report["many_to_many_warnings"] = proc.stderr.count(b"many-to-many relationship between")
        if proc.stderr:
            print(proc.stderr.decode(errors="replace"), file=sys.stderr)

        def run(name, mode, options):
            dest = root / name
            x = subprocess.run([args.java, "-jar", jar, "italk", mode, *options, "--out", dest],
                               cwd=root, capture_output=True, timeout=120)
            check(x.returncode == 0, (name, x.stderr[-700:]))
            check((dest / "WARNINGS.md").is_file() and b"Check gene symbols" in x.stderr, name)
            check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, name)
            report["products"][name] = {f.name: sha(f) for f in dest.glob("*.tsv")}
            return dest

        complete, idx, study = database(root, refs)
        # Verify the documented standalone export as a separate fresh process.
        export = root / "standalone-export"
        proc = subprocess.run([sys.executable, "-B", HERE.parent / "spyrrow_sources.py", "--italk-only",
                               "--rscript", args.rscript, "--inputs", refs, "--out", export],
                              cwd=root, capture_output=True, timeout=180)
        check(proc.returncode == 0, proc.stderr[-650:])
        check(sha(export / "italk.tsv") == sha(root / "italk.tsv"), "Standalone iTALK export")
        report["standalone_export_sha256"] = sha(export / "italk.tsv")
        report["cases"] = dict(reference=reference(root, run, complete, idx, study),
                               expression=expressions(root, run))
        names = ["spyrrow.tsv", "italk.tsv", "panel.tsv", "cells.tsv"]
        report["inputs"] = {file: sha(root / file) for file in names}
        report["expression_rows"] = len(read(root / "cells.tsv")) - 1
        check(sha(jar) == report["jar_sha256"], "JAR changed during comparison")
        if args.examples:
            args.examples.mkdir(mode=0o700)
            for file in names:
                shutil.copyfile(root / file, args.examples / file)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
