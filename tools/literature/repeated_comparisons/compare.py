#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test native complete-block ANOVA and pairwise comparisons against base R."""
import argparse
import csv
import json
import math
from pathlib import Path
import random
import shutil
import subprocess


# Each design uses shuffled long-form records. The control need not sort first.
CASES = [
    ("equal", "B-within-A", "gg", "separate", "holm-sidak", "-"),
    ("equal", "B-within-A", "none", "joint", "bonferroni", "v2"),
    ("equal", "A-within-B", "gg", "joint", "sidak", "-"),
    ("equal", "A-within-B", "none", "separate", "holm", "g2"),
    ("unequal", "B-within-A", "gg", "joint", "holm-sidak", "v2"),
    ("unequal", "B-within-A", "none", "separate", "sidak", "-"),
    ("unequal", "A-within-B", "gg", "separate", "none", "-"),
    ("unequal", "A-within-B", "none", "joint", "holm-sidak", "-"),
    ("unequal", "A-within-B", "gg", "joint", "holm", "g2"),
    ("one", "B", "gg", "separate", "holm-sidak", "-"),
    ("one", "B", "none", "separate", "bonferroni", "v2"),
    ("two-visits", "B", "gg", "separate", "none", "-"),
]


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as dst:
        table = csv.writer(dst, delimiter="\t", lineterminator="\n")
        table.writerow(header.split())
        table.writerows(rows)


def fixture(path, layout):
    sizes = {"equal": [6, 6, 6], "unequal": [4, 8, 5], "one": [9], "two-visits": [7]}[layout]
    rng = random.Random(701)
    rows = []
    for a, n in enumerate(sizes, 1):
        for i in range(n):
            offset = rng.gauss(0, 1.8)
            for j in range(1, 3 if layout == "two-visits" else 5):
                noise = rng.gauss(0, 0.18*a + 0.22*j)
                value = offset + 0.5*a + 0.3*j + 0.16*a*j + noise
                row = [f"s{a}_{i}"]
                if len(sizes) > 1:
                    row.append(f"g{a}")
                rows.append([*row, f"v{j}", value])
    rng.shuffle(rows)
    write(path, "subject B value" if len(sizes) == 1 else "subject A B value", rows)


def indexed(path, keys):
    data = {}
    with path.open(encoding="utf-8", newline="") as src:
        table = csv.DictReader(src, delimiter="\t")
        if not table.fieldnames or len(set(table.fieldnames)) != len(table.fieldnames):
            raise ValueError(f"Missing or repeated column in {path}")
        for row in table:
            key = tuple(row[k] for k in keys)
            if key in data or None in row or None in row.values():
                raise ValueError(f"Malformed or repeated row {key} in {path}")
            data[key] = row
    if not data:
        raise ValueError(f"No rows in {path}")
    return data


def check(directory, name, keys, maxima):
    expected = indexed(directory/f"{name}-reference.tsv", keys)
    observed = indexed(directory/"actual"/f"{name}.tsv", keys)
    if expected.keys() != observed.keys():
        raise ValueError(f"{directory.name} {name} key mismatch {expected.keys() ^ observed.keys()}")
    for key, row in expected.items():
        for field in row.keys() - set(keys):
            x, y = float(row[field]), float(observed[key][field])
            exact = field in {"n_first", "n_second", "family_size", "error_df"} or (
                field == "df" and name == "anova")
            if exact:
                valid = x == y
            elif field in {"p", "adjusted"}:
                valid = math.isclose(x, y, rel_tol=1e-8, abs_tol=1e-300)
            else:
                valid = math.isclose(x, y, rel_tol=1e-9, abs_tol=1e-10)
            if not (math.isfinite(x) and math.isfinite(y) and valid):
                raise ValueError(f"{directory.name} {name} {key} {field} expected {x}, got {y}")
            metric = f"{name}.{field}"
            maxima[metric] = max(maxima.get(metric, 0), abs(x-y))
    return len(expected)


def executable(name):
    value = shutil.which(name)
    if value is None:
        raise ValueError(f"Provide an executable for {name}")
    return Path(value).resolve(strict=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "rscript", "work", "out"):
        parser.add_argument("--"+flag, required=True)
    args = parser.parse_args()
    jar = Path(args.jar).resolve(strict=True)
    java, rscript = executable(args.java), executable(args.rscript)
    root = Path(args.work).absolute()
    out = Path(args.out).absolute()
    if out.exists():
        raise ValueError("Specify a new output report")
    root.mkdir(parents=True, exist_ok=False)
    settings = [(f"case{i:02}", *case) for i, case in enumerate(CASES, 1)]
    write(root/"cases.tsv", "case layout compare correction family adjust control", settings)
    for case, layout, *_ in settings:
        d = root/case
        d.mkdir()
        fixture(d/"input.tsv", layout)
    script = Path(__file__).resolve().with_name("reference.R")
    subprocess.run([rscript, "--vanilla", script], cwd=root, check=True)

    cases = []
    maxima = {}
    for case, layout, compare, correction, family, adjust, control in settings:
        directory = root/case
        command = [java, "-jar", jar, "factorial", "repeated", "--input", "input.tsv",
                   "--out", "actual", "--no-log", "--no-config", "--compare", compare,
                   "--correction", correction, "--adjust", adjust]
        if compare == "B":
            command.extend(["--design", "one-way"])
        else:
            command.extend(["--family", family])
        if control != "-":
            command.extend(["--control", control])
        subprocess.run(command, cwd=directory, check=True)
        status = json.loads((directory/"actual"/"analysis-status.json").read_text(encoding="utf-8"))
        if status["exit_code"] != 0:
            raise ValueError(f"Recorded nonzero exit in {case}")
        terms = check(directory, "anova", ["term"], maxima)
        pairs = check(directory, "pairs", ["family", "first", "second"], maxima)
        cases.append(dict(layout=layout, compare=compare, correction=correction, family=family,
                          adjust=adjust, control=control, anova_rows=terms, pair_rows=pairs))
    report = dict(status="PASS", cases=cases, invocations=len(cases),
                  anova_rows=sum(c["anova_rows"] for c in cases),
                  pair_rows=sum(c["pair_rows"] for c in cases), max_abs_errors=maxima)
    with out.open("x", encoding="utf-8", newline="\n") as dest:
        json.dump(report, dest, indent=2, allow_nan=False, sort_keys=True)
        dest.write("\n")


if __name__ == "__main__":
    main()
