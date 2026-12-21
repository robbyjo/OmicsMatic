# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit R050 Table 1 trends and the linked Table 2 counts from the published XML."""
import csv
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
import re
import xml.etree.ElementTree as ET


_XML = "PMC12256909.1.xml"
_SHA = "6c8e806c9370292473fb3b7b32cb48edb03356ac44fc1cd42e34968de045c092"
_LAMBDAS = ("1.05", "1.1", "1.2", "1.5", "2")
_T1 = ["Trait", "Trait code", "βˆOLS", "Minβˆτ", "Maxβˆτ", "Quantile with minβˆτ",
       "Quantile with maxβˆτ", "Linear trend p value", "Quadratic trend p value",
       "No. of observations"]
_T2 = ["Trait", "Trait code", *["λ = " + s for s in _LAMBDAS]]


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _text(node):
    return " ".join("".join(node.itertext()).split())


def _table(article, number, header):
    table = article.find(f".//table-wrap[@id='tbl{number}']")
    _check(table is not None and _text(table.find("label")) == f"Table {number}", "Missing table")
    cells = [list(map(_text, tr)) for tr in table.iter("tr")]
    _check(len(cells) == 26 and cells[0] == header, f"Check Table {number} size and header")
    _check(all(len(row) == len(header) for row in cells), f"Check Table {number} columns")
    _check(len({row[1] for row in cells[1:]}) == 25, f"Duplicate trait code in Table {number}")
    return cells[1:]


def _decimal(raw):
    value = Decimal(raw.replace("−", "-"))
    _check(value.is_finite(), f"Non-finite value {raw}")
    return value


def _p(raw):
    # In particular, <1E−300 is a strict upper bound, not a point estimate or a zero.
    value = _decimal(raw.removeprefix("<"))
    _check(0 < value <= 1, f"Invalid probability {raw}")
    if raw.startswith("<"):
        _check(value == Decimal("1E-300"), f"Check new censored threshold {raw}")
    return value


def _records(article):
    # Count row numbers from one including each table's header. Join on the published
    # trait codes and verify names before linking the non-equivalence counts.
    counts = {cells[1]: (i, cells) for i, cells in enumerate(_table(article, 2, _T2), 2)}
    grid = {Decimal(i) / 20 for i in range(1, 20)}
    rows = []
    for i, cells in enumerate(_table(article, 1, _T1), 2):
        trait, code, ols, low, high, qlow, qhigh, linear, quadratic, size = cells
        _check(code in counts, f"Unknown trait code {code}")
        j, linked = counts[code]
        _check(linked[0] == trait, f"Trait mismatch for {code}")
        flags = list(map(int, linked[2:]))
        _check(19 >= flags[0] and flags == sorted(flags, reverse=True) and flags[-1] >= 0,
               f"Invalid nested counts for {code}")
        n = int(size.replace(",", ""))
        _check(n > 0 and f"{n:,}" == size, f"Invalid sample count for {code}")
        _check(_decimal(low) <= _decimal(high) and abs(_decimal(ols)) <= 1,
               f"Check standardized estimates for {code}")
        _check(_decimal(qlow) in grid and _decimal(qhigh) in grid, f"Check grid for {code}")
        _p(linear)
        _p(quadratic)
        row = dict(estimate_id=f"R050.{code}", table1_row=i, trait=trait, trait_code=code,
                   ols_raw=ols, min_slope_raw=low, max_slope_raw=high, tau_min_raw=qlow,
                   tau_max_raw=qhigh, linear_p_raw=linear, quadratic_p_raw=quadratic,
                   observations_raw=size, n=n, bootstrap_m=min(n, 10000), table2_row=j)
        row.update(("flagged_lambda_" + label, k) for label, k in zip(_LAMBDAS, flags))
        rows.append(row)
    return rows


def _summary(article, rows):
    ids = {node.get("pub-id-type"): _text(node) for node in article.iter("article-id")}
    body = _text(article.find("body"))
    bounds = re.search(r"ranged from ([\d,]+) to ([\d,]+)", body)
    _check(bounds is not None and "n<10,000" in body and "m/n" in body, "Check sample size and bootstrap rule")
    stated_n = [int(s.replace(",", "")) for s in bounds.groups()]
    _check("seven of the 25" in body and "below 1E−03" in body and "Likelihood ratio" in body,
           "Check quadratic test definition")
    foot = article.find(".//table-wrap[@id='tbl2']/table-wrap-foot")
    reported = re.search(r"60% of traits \((\d+) of 25\).*?at least two.*?1\.2-fold", body)
    _check(foot is not None and "95% confidence" in _text(foot) and "outside" in _text(foot)
           and reported is not None and "only three" in _text(article.find(".//abstract")),
           "Check non-equivalence definitions")
    n = [r["n"] for r in rows]
    _check("positive and statistically significant βˆOLS" in body, "Check score direction assumption")
    outside = {r["trait_code"]: r["n"] for r in rows if not stated_n[0] <= r["n"] <= stated_n[1]}
    negative = [r["trait_code"] for r in rows if _decimal(r["ols_raw"]) < 0]
    upper_bounds = [r["trait_code"] for r in rows if r["linear_p_raw"].startswith("<")]
    _check(upper_bounds == ["BMI", "LDL"] and not any(r["quadratic_p_raw"].startswith("<") for r in rows),
           "Check censored p values")
    # Both upper bounds are far below the thresholds considered here.
    linear = [_p(r["linear_p_raw"]) for r in rows]
    cutoff = Decimal("1E-03")
    quadratic = [r["trait_code"] for r in rows if _p(r["quadratic_p_raw"]) < cutoff]
    equal = [r["trait_code"] for r in rows if _p(r["quadratic_p_raw"]) == cutoff]
    _check(len(quadratic) == 7 and equal == ["EGCY"], "Check strict quadratic cutoff")
    counts = {}
    for label in _LAMBDAS:
        key = "flagged_lambda_" + label
        values = [r[key] for r in rows]
        counts[label] = dict(quantiles_flagged=sum(values), traits_any=sum(k > 0 for k in values),
                             traits_at_least_two=sum(k >= 2 for k in values),
                             traits_none=[r["trait_code"] for r in rows if r[key] == 0])
    return dict(
        paper="R050", doi=ids["doi"], pmid=ids["pmid"], pmcid=ids["pmcid-ver"], sha256={_XML: _SHA},
        rows=len(rows), table1_observation_range=[min(n), max(n)], methods_range=stated_n,
        m_equals_n=sum(r["bootstrap_m"] == r["n"] for r in rows), negative_ols=negative,
        trends=dict(linear_below_1e_03=sum(p < cutoff for p in linear),
                    linear_below_1e_07=sum(p < Decimal("1E-07") for p in linear),
                    linear_reported_lt_1e_300=upper_bounds, quadratic_lr_below_1e_03=quadratic,
                    quadratic_lr_printed_at_1e_03=equal),
        table2=counts,
        discrepancies=dict(outside_methods_range=outside,
                           results_at_least_two_lambda_1_2=int(reported[1]),
                           table2_at_least_two_lambda_1_2=counts["1.2"]["traits_at_least_two"],
                           abstract_none_1_2_fold=3, table2_none_lambda_1_2=len(counts["1.2"]["traits_none"])),
        limitations=[
            "Table 1 contains rounded slopes and extrema. It lacks the full slope vector and joint covariance.",
            "The methods assume positive OLS slopes. Keep the two reported negative slopes and check score direction.",
            "Table 2 uses confidence intervals. The abstract's fold differences may describe point estimates.",
            "Counts use printed values and strict thresholds. Re-estimation requires authorized UK Biobank records.",
        ])


def prepare(refs: Path, dest: Path) -> dict:
    """Write one published.tsv row per Table 1 trait and return a JSON-ready audit."""
    raw = (refs / _XML).read_bytes()
    _check(sha256(raw).hexdigest() == _SHA, f"Restore the pinned R050 article {_XML}")
    article = ET.fromstring(raw)
    rows = _records(article)
    summary = _summary(article, rows)
    with (dest / "published.tsv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return summary
