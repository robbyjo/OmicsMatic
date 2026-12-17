# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic independent single-score and paired AUC checks. No study data or network access."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import scipy
from scipy.stats import mannwhitneyu

MODELS = ["base", "rounded", "constant", "perfect", "reverse", "copy"]
RULES = {"all": 0, "caption": 30, "plot": 40}


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(rows, *columns):
    result = {tuple(r[k] for k in columns): r for r in rows}
    check(len(rows) == len(result), "Duplicate output key")
    return result


def hanley_mcneil(auc, cases, controls):
    # Factored auctestr expression. Keep the case and control multipliers distinct.
    scale = auc * (1 - auc) / (cases * controls)
    return math.sqrt(scale * (1 + (cases-1)*(1-auc)/(2-auc) + (controls-1)*auc/(1+auc)))


def synthetic():
    rng = np.random.default_rng(37)
    data = {}
    for name, ncase, ncontrol in [
            ("cohort1", 30, 13), ("cohort2", 31, 19), ("cohort3", 40, 7), ("cohort4", 41, 17),
            ("tiny", 2, 2), ("one_case", 1, 4), ("one_control", 3, 1),
            ("no_controls", 42, 0), ("no_cases", 0, 6)]:
        rows = []
        for i in range(ncase+ncontrol):
            y = int(i < ncase)
            x = rng.normal() + 0.45*y
            if name == "tiny":
                x = [1, 2, 0, 1][i]
            rows.append([y, x, round(x + rng.normal()), 0, y, 1-y, x])
        rng.shuffle(rows)
        data[name, "traitA"] = rows
    # A different trait reuses sample labels. Two known cases and one unknown outcome are incomplete.
    data["cohort4", "traitB"] = data["cohort3", "traitA"] + [
        [1, 25, "NA", 0, 1, 0, 25], [1, "NA", 1, 0, 1, 0, 1], ["NA", 0, 0, 0, 1, 0, 0]]
    data["cohort1", "traitB"] = data["cohort1", "traitA"] + [[1, 2, 2, 0, 1, "NA", 2]]
    return data


def verify(a, root):
    runs = 0

    def cli(mode, rule, lines, code=0):
        nonlocal runs
        runs += 1
        file, out = root / f"input{runs}.tsv", root / f"output{runs}"
        if lines is not None:
            with file.open("w", encoding="utf-8", newline="") as f:
                csv.writer(f, delimiter="\t").writerows(lines)
        flags = ["--scores", ",".join(MODELS)] if mode == "evaluate" else []
        p = subprocess.run([a.java, "-jar", a.jar, "prs-validation", mode, "--input", file,
                            "--case-rule", rule, *flags, "--out", out, "--no-config", "--no-log"],
                           cwd=root, capture_output=True, timeout=90)
        check(p.returncode == code, (mode, rule, p.returncode, p.stdout[-600:], p.stderr[-800:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, "Missing diagnostic")
            check(not any((out / f).exists() for f in ("auc.tsv", "paired.tsv", "exclusions.tsv")), "Partial output")
        return out

    data = synthetic()
    predictions = [["cohort", "trait", "sample", "outcome", *MODELS]]
    predictions.extend([c, t, f"s{i}", *row] for (c, t), group in data.items() for i, row in enumerate(group))
    supplied = [["cohort", "trait", "model", "cases", "controls", "auc", "se"]]
    for n in (0, 1, 30, 31, 40, 41):
        supplied.extend([[f"c{n}", "trait", "low", n, 6, 0.01, 0.08],
                         [f"c{n}", "trait", "high", n, 6, 0.99, 0.12]])
    supplied.append(["absent", "trait", "high", 42, 0, 0.6, 0.05])
    errors = {k: [] for k in ("auc", "scipy_auc", "hanley_mcneil_se", "paired_delta",
                               "delong_se", "limits", "reported")}
    rules = {}

    def compare(metric, actual, expected):
        err = abs(float(actual)-float(expected))
        check(err <= 1e-12, (metric, actual, expected))
        errors[metric].append(err)

    def limits(row, center, se):
        compare("limits", row["lower95"], center - 1.96*se)
        compare("limits", row["upper95"], center + 1.96*se)

    def verify_exclusions(folder, expected):
        actual = Counter((r["cohort"], r["trait"], r["model"], r["reason"], int(r["rows"]))
                         for r in read(folder / "exclusions.tsv"))
        check(actual == Counter(expected), ("Exclusions", actual, expected))

    for rule, cutoff in RULES.items():
        out = cli("evaluate", rule, predictions)
        estimates = index(read(out / "auc.tsv"), "cohort", "trait", "model")
        paired = index(read(out / "paired.tsv"), "cohort", "trait", "model")
        expected, excluded, unavailable = set(), [], 0
        for (c, t), rows in data.items():
            complete = np.asarray([r for r in rows if "NA" not in r], dtype=float)
            if len(rows) != len(complete):
                excluded.append((c, t, "*", "incomplete", len(rows)-len(complete)))
            cases = complete[complete[:, 0] == 1, 1:]
            controls = complete[complete[:, 0] == 0, 1:]
            p, n = len(cases), len(controls)
            if p <= cutoff or n == 0:
                excluded.append((c, t, "*", "class_absent" if p*n == 0 else "case_rule", p+n))
                continue
            # Explicit case by control comparisons, preserving order across models.
            wins = (cases[:, None, :] > controls[None, :, :]) + 0.5*(cases[:, None, :] == controls[None, :, :])
            auc = wins.mean(axis=(0, 1))
            for j, model in enumerate(MODELS):
                key = (c, t, model)
                expected.add(key)
                row = estimates[key]
                check((int(row["cases"]), int(row["controls"]), row["se_source"]) == (p, n, "Hanley-McNeil"), row)
                compare("auc", row["auc"], auc[j])
                u = mannwhitneyu(cases[:, j], controls[:, j], method="asymptotic").statistic
                compare("scipy_auc", row["auc"], u/(p*n))
                se = hanley_mcneil(auc[j], p, n)
                compare("hanley_mcneil_se", row["se"], se)
                limits(row, auc[j], se)
                if j == 0:
                    continue
                diff = paired[key]
                check(diff["baseline"] == MODELS[0], diff)
                delta = auc[j] - auc[0]
                compare("paired_delta", diff["auc_difference"], delta)
                if min(p, n) < 2:
                    check(all(diff[f] == "NA" for f in ("se", "lower95", "upper95")), diff)
                    unavailable += 1
                    continue
                changes = wins[:, :, j] - wins[:, :, 0]
                var_cases = np.var(changes.mean(axis=1), ddof=1)/p
                var_controls = np.var(changes.mean(axis=0), ddof=1)/n
                se = math.sqrt(var_cases + var_controls)
                compare("delong_se", diff["se"], se)
                limits(diff, delta, se)
        check(estimates.keys() == expected, ("Estimate keys", rule))
        check(paired.keys() == {k for k in expected if k[2] != MODELS[0]}, ("Paired keys", rule))
        verify_exclusions(out, excluded)
        if rule == "all":
            check(float(estimates["tiny", "traitA", "base"]["upper95"]) > 1, "Clipped empirical limit")
        out = cli("reported", rule, supplied)
        published = index(read(out / "auc.tsv"), "cohort", "trait", "model")
        check(not (out / "paired.tsv").exists(), "Reported data cannot support paired comparisons")
        accepted, removed = set(), []
        for c, t, model, p, n, auc, se in supplied[1:]:
            if p <= cutoff or n == 0:
                removed.append((c, t, model, "class_absent" if p*n == 0 else "case_rule", p+n))
                continue
            key = (c, t, model)
            accepted.add(key)
            row = published[key]
            check((int(row["cases"]), int(row["controls"]), row["se_source"]) == (p, n, "supplied"), row)
            compare("reported", row["auc"], auc)
            compare("reported", row["se"], se)
            limits(row, auc, se)
        check(published.keys() == accepted, ("Reported keys", rule))
        verify_exclusions(out, removed)
        check(float(published["c41", "trait", "low"]["lower95"]) < 0 and
              float(published["c41", "trait", "high"]["upper95"]) > 1, "Clipped reported limits")
        check((out / "WARNINGS.md").is_file(), "Missing reported uncertainty warning")
        rules[rule] = dict(estimates=len(estimates), paired=len(paired), unavailable_se=unavailable,
                           exclusion_rows=len(excluded), supplied=len(published), supplied_exclusions=len(removed))

    cli("evaluate", "all", None, 3)
    cli("reported", "plot", [supplied[0], ["c", "t", "score", 40, 5, 0.7, 0.06]], 3)
    cli("evaluate", "all", predictions + [predictions[1]], 2)
    cli("evaluate", "all", [predictions[0], ["c", "t", "x", 2, *([1]*len(MODELS))]], 2)
    cli("reported", "all", [supplied[0], ["c", "t", "score", 31, 5, 1.01, 0.1]], 2)
    return dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), synthetic=True, cli_runs=runs,
                numpy=np.__version__, scipy=scipy.__version__, rules=rules,
                comparisons={k: len(x) for k, x in errors.items()},
                max_abs_error={k: float(max(x)) for k, x in errors.items()},
                diagnostics={"missing_input": 3, "no_eligible": 3, "duplicate_sample": 2,
                             "invalid_outcome": 2, "invalid_auc": 2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Use a new report path")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="prs-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["rules"], result["max_abs_error"])
