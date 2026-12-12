"""Recover all 2x2 tables allowed by ATLAS S1/S4, then compare published fits.

Usage: env-0.14.6/bin/python p240_study.py WORKBOOK NEW_OUTPUT
Optional --packaged COEFFICIENTS rechecks an existing output after Java execution.
"""
import argparse
import itertools
import math
from pathlib import Path
import numpy as np
import statsmodels
import statsmodels.api as sm
from scipy.stats import norm
from study_workbook import read_sheet, read_table, write_json, write_table


def counts(percent, total):
    center = round(10000 * float(percent))
    # Inclusion of half-unit endpoints gives a conservative interval for any tie rule.
    scale = 2_000_000
    low = (total * (2 * center - 1) + scale - 1) // scale
    high = total * (2 * center + 1) // scale
    if not 0 <= low <= high <= total:
        raise ValueError((percent, total, low, high))
    return list(range(low, high + 1))


def get_specifications(sheet, rows):
    if sheet == "S1":
        totals, pct, fields = (1464411, 104516), ("C", "E"), ("H", "I", "J", "K")
    else:
        totals, pct, fields = (326266, 74266), ("B", "C"), ("D", "E", "F", "G")
    source = {}
    for row, record in rows.items():
        if row < 8 or fields[0] not in record:
            continue
        label = record.get("A") or record["B"]
        source[label] = (row, [counts(record[col], n) for col, n in zip(pct, totals)], record)
    groups = {}
    for prefix, reference in [("Ethnoracial_", "Ethnoracial_White"), ("SmokingStatus_", "SmokingStatus_Never")]:
        levels = [label for label in source if label.startswith(prefix)]
        for index, total in enumerate(totals):
            assignments = [a for a in itertools.product(*(source[key][1][index] for key in levels))
                           if sum(a) == total]
            if not assignments:
                raise ValueError(f"Mutually exclusive categories do not sum to {total}: {prefix}")
            for position, key in enumerate(levels):
                groups[key, index] = sorted({(a[levels.index(reference)], a[position]) for a in assignments})
    for label, (row, cells, rec) in source.items():
        if rec[fields[0]] == "Reference":
            continue
        alternatives = []
        for index, (group, total) in enumerate(zip(cells, totals)):
            alternatives.append(groups.get((label, index), [(total - count, count) for count in group]))
        yield row, label, [float(rec[field]) for field in fields], list(itertools.product(*alternatives)), cells


def source_models(workbook, output):
    if statsmodels.__version__ != "0.14.6":
        raise RuntimeError("The reference comparison requires statsmodels 0.14.6.")
    points, measured, publications = [], [], []
    field_names = ("odds_ratio", "ci_low", "ci_high", "p")
    report = {"statsmodels": statsmodels.__version__, "sheets": {}}
    max_closed = [0.0] * 4
    for sheet in ("S1", "S4"):
        tally = {"contrasts": 0, "unique_tables": 0, "ambiguous_tables": 0, "candidate_tables": 0,
                 "odds_ci_all_within_published_rounding": 0, "p_inside_feasible_range": 0,
                 "one_candidate_agrees_all_four": 0, "mismatched_rows": []}
        for row, label, published, alternatives, cells in get_specifications(sheet, read_sheet(workbook, sheet)):
            tally["contrasts"] += 1
            tally["unique_tables" if len(alternatives) == 1 else "ambiguous_tables"] += 1
            tally["candidate_tables"] += len(alternatives)
            estimates = []
            for index, ((n00, n01), (n10, n11)) in enumerate(alternatives, 1):
                model = f"{sheet}-R{row}-{index}"
                freq = [n00, n10, n01, n11]
                x = [0, 0, 1, 1]
                y = [0, 1, 0, 1]
                for xx, yy, n in zip(x, y, freq):
                    points.append(dict(model=model, x=xx, y=yy, n=n))
                fit = sm.GLM(y, sm.add_constant(x), family=sm.families.Binomial(), freq_weights=freq).fit()
                if not fit.converged:
                    raise RuntimeError(f"{model} failed to converge")
                beta, se, z, p = [float(v[1]) for v in (fit.params, fit.bse, fit.tvalues, fit.pvalues)]
                lo, hi = map(float, fit.conf_int()[1])
                estimates.append((math.exp(beta), math.exp(lo), math.exp(hi), p))
                b0 = math.log(n11 * n00 / (n10 * n01))
                se0 = math.sqrt(sum(1 / n for n in freq))
                for i, delta in enumerate((abs(beta-b0), abs(se-se0), abs(z-b0/se0),
                                           abs(p - 2*norm.sf(abs(b0/se0))))):
                    max_closed[i] = max(max_closed[i], delta)
                measured.append(dict(model=model, term="x", estimate=beta, std_error=se, statistic=z,
                                     pvalue=p, ci_low=lo, ci_high=hi, n=sum(freq)))
            lows = np.min(estimates, axis=0)
            highs = np.max(estimates, axis=0)
            # OR/CI were rounded to 6 decimals. P is full precision; allow
            # relative IRLS covariance tolerance in the tails and 1e-300 near underflow.
            tol = [5.00001e-7]*3 + [max(1e-300, 2e-5 * abs(published[3]))]
            inside = [lo-t <= target <= hi+t for lo, hi, t, target in zip(lows, highs, tol, published)]
            same = any(all(abs(a-b)<=t for a,b,t in zip(point, published,tol)) for point in estimates)
            tally["odds_ci_all_within_published_rounding"] += int(all(inside[:3]))
            tally["p_inside_feasible_range"] += int(inside[3])
            tally["one_candidate_agrees_all_four"] += int(same)
            if not all(inside) or not same:
                tally["mismatched_rows"].append(row)
            details = dict(sheet=sheet, excel_row=row, feature=label, candidate_count=len(alternatives),
                           unenrolled_min=min(cells[0]), unenrolled_max=max(cells[0]),
                           enrolled_min=min(cells[1]), enrolled_max=max(cells[1]))
            for i, field in enumerate(field_names):
                details.update({field+"_published":published[i], field+"_min":lows[i], field+"_max":highs[i],
                                field+"_inside":bool(inside[i])})
            publications.append(details)
        report["sheets"][sheet] = tally
    report["max_abs_original_vs_analytic_beta_se_z_p"] = max_closed
    write_table(output/"points.tsv", ["model","x","y","n"], points)
    write_table(output/"original.tsv", measured[0].keys(), measured)
    write_table(output/"publication.tsv", publications[0].keys(), publications)
    write_json(output/"reference-summary.json", report)


def package_check(output, package):
    original = {r["model"]:r for r in read_table(output/"original.tsv")}
    actual = {r["model"]:r for r in read_table(package) if r["term"]=="x"}
    if actual.keys() != original.keys():
        raise ValueError("Packaged and upstream model identifiers differ")
    fields = "estimate std_error statistic pvalue ci_low ci_high".split()
    diffs = {field:max(abs(float(actual[k][field])-float(r[field])) for k,r in original.items())
             for field in fields}
    report = {"models":len(actual), "max_absolute_differences":diffs}
    write_json(output/"package-summary.json", report)
    if max(diffs.values()) > 1e-8:
        raise ArithmeticError(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--packaged", type=Path)
    args = parser.parse_args()
    if args.packaged:
        package_check(args.output, args.packaged)
    else:
        args.output.mkdir(mode=0o700)
        source_models(args.workbook, args.output)
