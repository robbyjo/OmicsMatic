"""Independent P103 REVEL checks for the published S4 counts and S5 all-case ranking.

Run with a private working directory. Only the returned aggregate summary is shareable.
"""
import csv
import math
from collections import Counter
from itertools import product
from pathlib import Path
from statistics import NormalDist

from workbook import sheet


CAP = 2982  # Estimated excess de novo missense variants in P103.


def _require(condition, detail):
    if not condition:
        raise ValueError(f"P103 REVEL: {detail}")


def _compare(actual, expected, detail, tolerance=1e-12):
    error = abs(float(actual) - expected)
    _require(error <= tolerance, f"{detail}: got {actual}, expected {expected}")
    return error


def _read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def _indexed(path, *fields):
    rows = _read(path)
    index = {tuple(row[k] for k in fields): row for row in rows}
    _require(len(rows) == len(index), f"duplicate keys in {path.name}")
    return index


def _matrix(rows, phenotype):
    start, = [i + 1 for i, r in enumerate(rows) if r.get("A") == phenotype.title() + " P-Values"]
    columns = {name: col for col, name in rows[start].items() if col != "A" and name}
    body = {r["A"]: r for r in rows[start + 1:start + 1 + len(columns)]}
    _require(len(columns) == 19 and columns.keys() == body.keys(), f"S4 {phenotype} matrix")
    return {(a, b): float(row[col]) for a, row in body.items() for b, col in columns.items()}


def _severity(book, directory, run):
    rows = [r for r in sheet(book, 5) if r]
    source = directory / "P103-odds.tsv"
    dest = directory / "P103-odds"
    endpoints = ("death", "onset")
    models = {}
    with source.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("phenotype", "model", "a", "b", "c", "d"))
        for trait in endpoints:
            values = models[trait] = {}
            for r in rows:
                if r.get("B") != trait:
                    continue
                name = r["A"]
                counts = tuple(int(r[k]) for k in "CDEF")
                _require(min(counts) > 0 and name not in values, f"S4 {trait} invalid or duplicate counts")
                writer.writerow((trait, name, *counts))
                a, b, c, d = counts
                values[name] = (counts, a*d/(b*c), math.sqrt(sum(1/x for x in counts)), float(r["G"]))
            _require(len(values) == 20, f"S4 {trait} model count")

    run("severity-odds", ["--input", str(source)], dest)
    odds = _indexed(dest / "odds.tsv", "phenotype", "model")
    pairs = _indexed(dest / "pairwise.tsv", "phenotype", "model1", "model2")
    _require(len(odds) == 40 and len(pairs) == 800, "S4 Java output row counts")
    results = {}
    for trait, values in models.items():
        published = _matrix(rows, trait)
        revel, = [m for m in values if m.casefold() == "revel"]
        popeve, = [m for m in values if m.casefold() == "popeve"]
        # MVP has source counts but no row in either released comparison matrix.
        released = {m for m in values if m.casefold() != "mvp"}
        _require(set(published) == set(product(released, repeat=2)), f"S4 {trait} model labels")
        or_errors, p_errors, java_errors = [], [], []
        zeros = 0
        for name, (counts, ratio, se, reported) in values.items():
            row = odds[trait, name]
            _require(tuple(int(row[k]) for k in "abcd") == counts, f"S4 {trait} {name} counts")
            or_errors.append(_compare(reported, ratio, "S4 published odds"))
            java_errors.append(_compare(row["odds_ratio"], ratio, "Java odds"))
            _compare(row["log_odds_ratio"], math.log(ratio), "log odds")
            _compare(row["log_standard_error"], se, "standard error")
            for other, (_, ratio2, se2, _) in values.items():
                pair = pairs[trait, name, other]
                z = math.log(ratio / ratio2) / math.hypot(se, se2)
                stable = math.erfc(abs(z) / math.sqrt(2))
                literal = 2 * (1 - NormalDist().cdf(abs(z)))
                _compare(pair["z"], z, "z score")
                _compare(pair["published_form_p"], literal, "published-form P")
                _compare(pair["upper_tail_p"], stable, "stable P", max(1e-300, stable * 1e-10))
                java_errors.append(abs(float(pair["upper_tail_p"]) - stable))
                if (name, other) in published:
                    p = published[name, other]
                    p_errors.append(_compare(p, stable, "S4 published P"))
                    zeros += int(p == 0 and stable > 0)

        counts, ratio, _, _ = values[revel]
        results[trait] = dict(
            REVEL_2x2=dict(zip("abcd", counts)), REVEL_OR=ratio,
            REVEL_vs_popEVE_p=published[revel, popeve],
            REVEL_vs_popEVE_stable_p=float(pairs[trait, revel, popeve]["upper_tail_p"]),
            REVEL_matrix_cells=sum(revel in pair for pair in published),
            model_count_rows=len(values), published_P_values_checked=len(p_errors),
            printed_zeros_with_positive_stable_P=zeros, max_abs_published_OR_error=max(or_errors),
            max_abs_published_P_error=max(p_errors), max_abs_java_OR_or_P_error=max(java_errors))
    return results


def _ranking(book, directory, run):
    model, = [r for r in sheet(book, 2) if r.get("A", "").casefold() == "revel"]
    rows = iter(sheet(book, 6))
    header = next(r for r in rows if "subject_id" in r.values())
    columns = {v: k for k, v in header.items()}
    _require(header.get("AI", "").casefold() == "revel", "unexpected S5 score column")
    source = directory / "P103-ap.tsv"
    dest = directory / "P103-ap"
    units, maxima, alleles = {}, {}, set()
    total = missing = 0
    with source.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("unit", "label", "score"))
        for r in rows:
            if not r:
                continue
            total += 1
            alleles.add(tuple(r[columns[k]] for k in ("chrom", "pos", "ref", "alt")))
            cohort, subject = r[columns["cohort"]], r[columns["subject_id"]]
            _require(cohort in ("SDD", "control") and subject, "invalid S5 cohort or subject")
            key = (cohort, subject)
            unit = units.setdefault(key, len(units) + 1)
            raw = r.get("AI", "")
            # Retain repeated observations and units with only missing scores.
            writer.writerow((unit, int(cohort == "SDD"), raw or "NA"))
            if raw:
                score = float(raw)
                _require(0 <= score <= 1, "invalid S5 REVEL score")
                maxima[key] = max(score, maxima.get(key, score))
            else:
                missing += 1
    _require((total, len(alleles)) == (26658, 25472), "S5 observation or allele count")

    run("benchmark", ["--input", str(source), "--score", "score", "--label", "label",
                      "--unit", "unit", "--max-positives", str(CAP)], dest)
    metrics, = _read(dest / "metrics.tsv")
    curve = _read(dest / "precision-recall.tsv")
    cases = Counter(s for (c, _), s in maxima.items() if c == "SDD")
    controls = Counter(s for (c, _), s in maxima.items() if c == "control")
    positives, negatives = sum(cases.values()), sum(controls.values())
    counts = dict(units=len(units), missing_units=len(units)-len(maxima), positives=positives,
                  negatives=negatives, max_positives=CAP)
    _require(positives >= CAP and negatives > 0, "insufficient scored units")
    _require(metrics["group"] == "all" and all(int(metrics[k]) == n for k, n in counts.items()),
             "Java benchmark group or unit counts")

    thresholds = sorted(cases.keys() | controls.keys(), reverse=True)
    _require(len(curve) == len(thresholds), "Java threshold count")
    tp = fp = 0
    ap = full = capped = concordance = 0.0
    for score, row in zip(thresholds, curve):
        before = tp
        tp += cases[score]
        fp += controls[score]
        precision = tp / (tp + fp)
        _require(row["group"] == "all" and float(row["threshold"]) == score and
                 (int(row["true_positives"]), int(row["false_positives"])) == (tp, fp),
                 "Java threshold or tie-block counts")
        _compare(row["precision"], precision, "precision")
        _compare(row["recall"], tp / positives, "recall")
        # AUC counts controls below each case and half of the tied controls.
        concordance += cases[score] * (negatives - fp + controls[score] / 2)
        ap += cases[score] * precision
        weight = min(tp, CAP) - min(before, CAP)
        full += weight * precision
        if before < CAP <= tp:
            boundary = dict(score=score, previous_true_positives=before, true_positives=tp,
                            previous_false_positives=fp-controls[score], false_positives=fp)
            # The S1 convention inferred from VEST4 caps cases and keeps all tied controls.
            precision = CAP / (CAP + fp)
        capped += weight * precision

    result = dict(average_precision=ap / positives, roc_auc=concordance / (positives * negatives),
                  capped_average_precision=full / CAP, capped_precision_average_precision=capped / CAP)
    error = max(_compare(metrics[k], value, k) for k, value in result.items())
    target = float(model["C"])
    _compare(capped / CAP, target, "S1 all-case AP", 5e-10)
    return dict(**counts, **result, observations=total, distinct_alleles=len(alleles),
                missing_observations=missing, tie_blocks=len(curve), cap_boundary=boundary,
                published_all_cases=target, full_tie_difference=full / CAP-target,
                paper_cap_difference=capped / CAP-target, max_abs_java_metric_error=error,
                published_diagnosed_cases=float(model["B"]), diagnosed_cases_status="unresolved")


def verify(workbook: Path, directory: Path, run) -> dict:
    """Compare Java with the workbook and an independent standard-library calculation."""
    directory.mkdir(parents=True, exist_ok=True)
    return dict(status="PASS", severity=_severity(workbook, directory, run),
                all_cases=_ranking(workbook, directory, run))
