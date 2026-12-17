# SPDX-License-Identifier: GPL-3.0-or-later
"""P046 held-out score audit. The caller verifies the workbook digest before study()."""

from bisect import bisect_left, bisect_right
import csv
from io import BytesIO
import math

import openpyxl


# Supplementary Table 8, Tab8_5. The last value in each row is the printed
# ROC AUC in Extended Data Fig. 7d (doi:10.1038/s41586-026-10987-6).
# Other entries are counts from the score columns, including same-class ties.
#         n+,   n-, thresholds, tied blocks, printed AUC
_CONTROLS = {
    "vRG": (6675, 5867, 12457, 85, "0.935"),
    "oRG": (6590, 5906, 11136, 358, "0.975"),
    "OPC": (6141, 5772, 11852, 60, "0.957"),
    "MG":  (5729, 5451, 11103, 77, "0.961"),
}


def _require(condition, message):
    if not condition:
        raise ValueError(f"P046 score verification failed. {message}")


def _scores(payload):
    scores = {group: ([], []) for group in _CONTROLS}
    book = openpyxl.load_workbook(BytesIO(payload), read_only=True, data_only=True)
    try:
        sheet = book["Tab8_5"]
        rows = sheet.iter_rows(min_row=3, values_only=True)
        _require(next(rows)[::4] == tuple(_CONTROLS), "Unexpected group order in Tab8_5.")
        # Preserve the worksheet's literal spelling. Only the eight numeric
        # columns are used. Each has its own number of observations.
        headers = next(rows)[1::2]
        _require(headers == ("Pos_Predicition", "Neq_Prediciton") * 4,
                 "Unexpected positive and negative score headings.")
        columns = [column for pair in scores.values() for column in pair]
        for row in rows:
            for column, value in zip(columns, row[1::2], strict=True):
                if value is not None:
                    _require(type(value) in (int, float) and math.isfinite(value),
                             "Expected finite numbers in the score columns.")
                    column.append(value)
    finally:
        book.close()
    for group, (positive, negative) in scores.items():
        _require((len(positive), len(negative)) == _CONTROLS[group][:2],
                 f"{group} class counts differ from Supplementary Table 8.")
    return scores


def _records(path, fields):
    with path.open(encoding="utf-8", newline="") as table:
        reader = csv.DictReader(table, delimiter="\t")
        _require(reader.fieldnames == fields.split(), f"Unexpected columns in {path.name}.")
        for row in reader:
            _require(None not in row and None not in row.values(), f"Malformed row in {path.name}.")
            _require(row["group"] in _CONTROLS, f"Unexpected group in {path.name}.")
            yield row


def _close(actual, expected, group, name):
    _require(math.isclose(float(actual), expected, rel_tol=0.0, abs_tol=2e-11),
             f"{group} has an incorrect {name}.")


def _audit(group, pair, summary, curve):
    positives, negatives = map(sorted, pair)
    p, n, thresholds, tied_blocks, printed = _CONTROLS[group]
    # Count every positive-negative comparison independently of the curve.
    wins = sum(bisect_left(negatives, score) for score in positives)
    tied_pairs = sum(bisect_right(negatives, score) for score in positives) - wins
    auc = (wins + tied_pairs / 2) / (p * n)
    _require(f"{auc:.3f}" == printed, f"{group} disagrees with Extended Data Fig. 7d.")
    _close(summary["roc_auc"], auc, group, "ROC AUC")
    _require(f"{float(summary['roc_auc']):.3f}" == printed, f"{group} rounded ROC AUC differs.")
    counts = tuple(int(summary[key]) for key in ("positives", "negatives", "thresholds", "tied_blocks"))
    _require(counts == (p, n, thresholds, tied_blocks), f"{group} performance counts differ.")

    distinct = sorted(set(positives).union(negatives), reverse=True)
    _require(len(distinct) == len(curve) == thresholds, f"{group} threshold count differs.")
    ties = old_tp = old_fp = 0
    pr_terms, ap_terms = [], []
    for score, row in zip(distinct, curve, strict=True):
        _require(float(row["threshold"]) == score, f"{group} threshold value or order differs.")
        tp = p - bisect_left(positives, score)
        fp = n - bisect_left(negatives, score)
        _require((int(row["tp"]), int(row["fp"])) == (tp, fp), f"{group} curve counts differ.")
        _close(row["recall"], tp / p, group, "recall")
        _close(row["fpr"], fp / n, group, "false-positive rate")
        _close(row["precision"], tp / (tp + fp), group, "precision")

        previous = old_tp + old_fp
        added = tp + fp - previous
        ties += added > 1
        if tp > old_tp:
            # Integrate precision over this block, interpolating the counts
            # linearly. Average precision instead uses its right endpoint.
            recall_step = (tp - old_tp) / p
            fraction = (tp - old_tp) / added
            mean = fraction
            if previous:
                mean += (old_tp - previous * fraction) * math.log1p(added / previous) / added
            pr_terms.append(recall_step * mean)
            ap_terms.append(recall_step * tp / (tp + fp))
        old_tp, old_fp = tp, fp
    _require(ties == tied_blocks, f"{group} tie count differs.")
    pr, ap = math.fsum(pr_terms), math.fsum(ap_terms)
    _close(summary["pr_integral"], pr, group, "integrated precision")
    _close(summary["average_precision"], ap, group, "average precision")
    return {
        "positives": p, "negatives": n, "thresholds": thresholds, "tied_blocks": ties,
        "positive_wins": wins, "tied_pairs": tied_pairs, "roc_auc": auc,
        "figure_7d_roc_auc": printed, "pr_integral": pr, "average_precision": ap,
    }


def study(payload, root, run):
    """Verify the published scores and return aggregate checks only."""
    scores = _scores(payload)
    path = root / "scores.tsv"
    with path.open("x", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(("group", "id", "label", "score"))
        index = 0
        for group, pair in scores.items():
            for label, column in zip((1, -1), pair, strict=True):
                for score in column:
                    index += 1
                    writer.writerow((group, f"s{index}", label, score))

    directory = run("evaluate", path)
    by_group = {}
    columns = "group positives negatives thresholds tied_blocks roc_auc pr_integral average_precision"
    for row in _records(directory / "performance.tsv", columns):
        _require(row["group"] not in by_group, "Duplicate performance group.")
        by_group[row["group"]] = row
    _require(by_group.keys() == _CONTROLS.keys(), "Missing performance group.")
    curves = {group: [] for group in scores}
    for row in _records(directory / "curve.tsv", "group threshold tp fp recall precision fpr"):
        curves[row["group"]].append(row)
    return {group: _audit(group, pair, by_group[group], curves[group])
            for group, pair in scores.items()}
