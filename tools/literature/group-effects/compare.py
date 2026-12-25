# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the Java group fits and supplied-coefficient tests to the independent R tables."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def key(r):
    return r["stratum"], r.get("group")


def compare(path, source):
    observed, expected = rows(path), rows(source)
    actual = {key(r): r for r in observed}
    require(len(actual) == len(observed) == len(expected) > 0 and set(actual) == set(map(key, expected)), path)
    errors = {}
    compared = 0
    for ref in expected:
        row = actual[key(ref)]
        for column, target in ref.items():
            value = row[column]
            if column in {"stratum", "group", "test", "reference", "status"} or target == "NA":
                require(value == target, (path, key(ref), column, value, target))
                continue
            a, b = float(value), float(target)
            tol = 0 if column == "p_value" else 2e-11
            require(math.isfinite(a) and math.isclose(a, b, rel_tol=2e-10, abs_tol=tol),
                    (path, key(ref), column, a, b))
            errors[column] = max(errors.get(column, 0), abs(a-b))
            compared += 1
    return {"rows": len(actual), "numeric_cells": compared, "max_absolute_errors": errors}


def validate_heatmap(directory):
    data = rows(directory/"effects.tsv")
    tab = rows(directory/"heatmap.tsv")
    grid = {r["stratum"]: r for r in tab}
    require(len(tab) == len(grid) == len({r["stratum"] for r in data}), directory)
    require(set(tab[0]) == {"stratum"} | {r["group"] for r in data}, directory)
    root = ET.parse(directory/"heatmap.svg").getroot()
    require(root.tag.endswith("}svg") and len(root.findall(".//{*}rect")) >= len(data), "SVG cells")
    for r in data:
        val = float(grid[r["stratum"]][r["group"]])
        signed = math.copysign(float(r["neg_log10_p"]), float(r["estimate"]))
        require(val == signed, (directory, key(r), val, signed))
    return len(data)


def run(java, jar, base, work):
    work.mkdir()
    results = {"tables": {}, "study": {}, "heatmap_cells": 0}

    def invoke(name, op, src, *opts, code=0):
        dest = work/name
        cmd = [java, "-jar", jar, "r-stats", op, "--input", src, "--out", dest, *opts]
        process = subprocess.run(cmd, capture_output=True, encoding="utf-8", errors="replace")
        require(process.returncode == code, (name, process.returncode, process.stderr[-400:]))
        require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code, name)
        if code:
            tag = {2: "FAIL2", 3: "SKIP3"}[code]
            require(tag in process.stderr and tag in (dest/"WARNINGS.md").read_text(), name)
            require(not list(dest.glob("*.tsv")) and not list(dest.glob("*.svg")), name)
        return dest

    control = base/"ref-full"
    for name, opts in {
        "unit": [], "weighted": ["--se", "se"],
        "chisq": ["--se", "se", "--test", "Chisq"],
        "fixed": ["--se", "se", "--test", "Chisq", "--dispersion", "1"],
        "explicit": ["--weight", "weight"]
    }.items():
        dest = invoke(name, "group-anova", control/"controls.tsv", "--response", "y", "--strata", "stratum",
                      "--group", "group", "--effects", "true", "--heatmap", "true", *opts)
        profile = "weighted" if name == "explicit" else name
        for table in ["anova", "effects", "pooled"]:
            results["tables"][name+"."+table] = compare(dest/(table+".tsv"), control/(profile+"-"+table+".tsv"))
        results["heatmap_cells"] += validate_heatmap(dest)

    for name, source in [("full", "study.tsv"), ("inferred", "inferred.tsv")]:
        supplied = base/source
        dest = invoke(name, "group-summary", supplied, "--reference", "t", "--heatmap", "true")
        require("Summary tests" in (dest/"WARNINGS.md").read_text(), "summary warning")
        results["tables"][name] = compare(dest/"effects.tsv", base/("ref-"+name)/"published-effects.tsv")
        results["heatmap_cells"] += validate_heatmap(dest)
        computed = rows(dest/"effects.tsv")
        target = rows(supplied)
        require(len(computed) == 296 and list(map(key, computed)) == list(map(key, target)), name)
        errors = [abs(float(r["neg_log10_p"]) + math.log10(float(t["published_p"])))
                  for r, t in zip(computed, target)]
        dfs = sorted({int(r["df"]) for r in computed})
        count = sum(error <= 1e-8 for error in errors)
        results["study"][name] = {"input_sha256": hashlib.sha256(supplied.read_bytes()).hexdigest(),
                                  "compared": len(errors), "within_1e-8_log10": count,
                                  "max_abs_log10_error": max(errors), "residual_df": dfs}
        require(count == (296 if name == "inferred" else 0), results["study"][name])

    invalid = work/"invalid.tsv"
    invalid.write_text("y\tse\tg\n1\t0.2\tfirst\n2\t0\tsecond\n")
    invoke("bad", "group-anova", invalid, "--se", "se", "--group", "g", "--response", "y", code=2)
    invoke("absent", "group-summary", work/"absent.tsv", "--reference", "t", code=3)
    results.update(negative_controls=2, numeric_cells=sum(t["numeric_cells"] for t in results["tables"].values()))
    (work/"summary.json").write_text(json.dumps(results, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(results["study"], indent=2), results["numeric_cells"], results["heatmap_cells"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("base", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    try:
        run(args.java, args.jar, args.base, args.work)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Check Java and prepare both R reference sets. {exc}\n")
    except (OSError, ValueError, KeyError, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Inspect input data and reference differences. {exc}\n")
