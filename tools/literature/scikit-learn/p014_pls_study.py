"""Reconstruct the P014 two-component PLS-DA fit from Supplementary Table 14 and assess Figure 2."""
import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np


CATEGORIES = ("Diet", "Fossil", "Modern", "Soil", "Soil Carbonate")
BOOK_SHA = "1b0846c6c80ffa50e353ab398ff25254c09638f7985905c0d73b80c6123f74b0"
PDF_SHA = "465e9273214ca06a6dfd735f2c173defd9c5cbb723f1851e329359c43c7f663d"


def verify(path, expected):
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    if digest != expected:
        raise ValueError(f"Unexpected input SHA-256 for {path.name}. Obtain the cited PMC version.")


def table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def write_json(path, data):
    text = json.dumps(data, indent=2, ensure_ascii=False, allow_nan=False)
    with path.open("x", encoding="utf-8") as f:
        f.write(text + "\n")


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        data = csv.reader(f, delimiter="\t")
        header = next(data)
        data = list(data)
    return header[1:], [r[0] for r in data], np.asarray([r[1:] for r in data], dtype=float)


def extract(book_path, out):
    from openpyxl import load_workbook
    from scipy.stats import f_oneway, kruskal
    from sklearn.preprocessing import StandardScaler

    verify(book_path, BOOK_SHA)
    book = load_workbook(book_path, read_only=True, data_only=True)
    try:
        raw, anova, kw, vip = (list(sheet.values)[2:] for sheet in book.worksheets)
    finally:
        book.close()
    labels, measurements = {}, defaultdict(list)
    valid = 0
    for row in raw:
        name, intensity, sample, category = row[5], row[9], row[11], row[12]
        if category not in CATEGORIES:
            raise ValueError("Unexpected category in supplementary abundance table")
        sample = sample.strip()
        if labels.setdefault(sample, category) != category:
            raise ValueError("A sample has conflicting labels")
        if name is None or not isinstance(intensity, (int, float)):
            continue
        measurements[sample, str(name).strip()].append(float(intensity))
        valid += 1
    samples = sorted(labels)
    names = sorted({f for _, f in measurements})
    sample_idx = {s: i for i, s in enumerate(samples)}
    feature_idx = {name: i for i, name in enumerate(names)}
    values = np.zeros((len(samples), len(names)), dtype=np.float64)
    for (sample, name), intensities in measurements.items():
        values[sample_idx[sample], feature_idx[name]] = np.mean(intensities)

    names_used = [row[0].strip() for row in anova if row[0]]
    if len(names_used) != len(set(names_used)) or len(names_used) != 100:
        raise ValueError("Expected 100 distinct study metabolites in Table 14b")
    positions = [feature_idx[f] for f in names_used]
    predictors = values[:, positions]
    y = np.array([CATEGORIES.index(labels[s]) for s in samples])
    groups = [predictors[y == i] for i in range(len(CATEGORIES))]
    F, p_f = f_oneway(*groups, axis=0)
    H, p_h = kruskal(*groups, axis=0)
    published_f = {row[0].strip(): row[1:3] for row in anova if row[0]}
    published_h = {row[0].strip(): row[1:3] for row in kw if row[0]}
    variable_ranking = np.argsort(-np.var(values, axis=0), kind="stable")[:100]
    selection_overlap = len(set(names_used) & {names[i] for i in variable_ranking})
    summary = {
        "raw_workbook_rows": len(raw), "usable_abundance_rows": valid,
        "distinct_nonempty_sample_feature_pairs": len(measurements),
        "named_features_with_numeric_area": len(names), "samples": len(samples),
        "sample_counts": dict(Counter(labels.values())),
        "class_codes": dict(zip(CATEGORIES, range(len(CATEGORIES)))),
        "predictors": len(names_used), "positive_cells_in_model_matrix": int((predictors > 0).sum()),
        "selected_duplicate_cells": sum(len(v) > 1 for (s, f), v in measurements.items() if f in set(names_used)),
        "raw_variance_top_100_overlap_with_published_100": selection_overlap,
        "ANOVA_F_matches": int(np.isclose(F, [published_f[f][0] for f in names_used], rtol=1e-7, atol=1e-12).sum()),
        "ANOVA_p_matches": int(np.isclose(p_f, [published_f[f][1] for f in names_used], rtol=1e-7, atol=0).sum()),
        "Kruskal_Wallis_H_matches": int(np.isclose(H, [published_h[f][0] for f in names_used], rtol=1e-7, atol=1e-12).sum()),
        "Kruskal_Wallis_p_matches": int(np.isclose(p_h, [published_h[f][1] for f in names_used], rtol=1e-7, atol=1e-12).sum())
    }
    table(out / "predictors.tsv", ["sample", *names_used],
          ([s, *row] for s, row in zip(samples, predictors)))
    standardized = StandardScaler().fit_transform(predictors)
    table(out / "standardized-predictors.tsv", ["sample", *names_used],
          ([s, *row] for s, row in zip(samples, standardized)))
    table(out / "published-pca.tsv", ["feature", "PC1", "PC2"],
          ((row[0].strip(), row[3], row[4]) for row in anova if row[0]))
    table(out / "response.tsv", ["sample", "category_code"], zip(samples, y))
    table(out / "labels.tsv", ["sample", "category"], ((s, labels[s]) for s in samples))
    table(out / "published-vip.tsv", ["feature", "VIP"], (r[:2] for r in vip if r[0]))
    write_json(out / "preparation.json", summary)


def figure_points(path):
    import pymupdf

    verify(path, PDF_SHA)
    with pymupdf.open(path) as doc:
        page = doc[3]
        shapes = page.get_drawings()
        words = page.get_text("words")
    # Each printed numeric tick is assigned to the nearest short tick stroke on its axis.
    ticks = {"x": [], "y": []}
    for shape in shapes:
        if shape["fill"] is not None or len(shape["items"]) != 1:
            continue
        rect = shape["rect"]
        if rect.width == 0 and 2 < rect.height < 3 and rect.y0 > 230:
            w = min((w for w in words if 237 < w[1] < 245 and w[4].replace("–", "-").lstrip("-").isdigit()),
                    key=lambda w: abs((w[0] + w[2]) / 2 - rect.x0))
            ticks["x"].append((float(w[4].replace("–", "-")), rect.x0))
        elif rect.height == 0 and 2 < rect.width < 3 and 138 < rect.x0 < 141:
            w = min((w for w in words if 127 < w[0] < 135 and w[4].replace("–", "-").lstrip("-").isdigit()),
                    key=lambda w: abs((w[1] + w[3]) / 2 - rect.y0))
            ticks["y"].append((float(w[4].replace("–", "-")), rect.y0))
    for axis in ("x", "y"):
        if sorted(value for value, coordinate in ticks[axis]) != [-6, -4, -2, 0, 2, 4]:
            raise ValueError(f"Unexpected printed {axis} ticks")
    (sx, bx), (sy, by) = [np.polyfit(*np.array(ticks[axis]).T, 1) for axis in ("x", "y")]
    # Legend symbols have the same fills as plotted observations and lie right of the panel.
    filled = [s for s in shapes if s["fill"] is not None]
    legends = sorted((s for s in filled if s["rect"].x0 > 420), key=lambda s: s["rect"].y0)
    printed_order = ["Fossil", "Modern", "Diet", "Soil Carbonate", "Soil"]
    if len(legends) != 5:
        raise ValueError("Unexpected figure legend")
    color_class = {s["fill"]: label for s, label in zip(legends, printed_order)}
    points = []
    for shape in filled:
        rect = shape["rect"]
        if rect.x0 > 420:
            continue
        px, py = (rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2
        points.append((color_class[shape["fill"]], (px-bx)/sx, (py-by)/sy,
                       rect.width/2, rect.height/2))
    return points, np.array([sx, sy])


def fit_original(inputs, out):
    import scipy
    import sklearn
    from sklearn.cross_decomposition import PLSRegression
    from sklearn.decomposition import PCA
    from sklearn.preprocessing import StandardScaler
    from threadpoolctl import threadpool_limits

    features, samples, x = rows(inputs / "predictors.tsv")
    _, response_ids, y = rows(inputs / "response.tsv")
    if samples != response_ids:
        raise ValueError("Response labels differ from predictor labels")
    with threadpool_limits(limits=1):
        fit = PLSRegression(n_components=2, scale=True, max_iter=500, tol=1e-6).fit(x, y)
        pca = PCA(n_components=2, svd_solver="full").fit(StandardScaler().fit_transform(x))
    table(out / "pca-loadings.tsv", ["feature", "PC1", "PC2"],
          ([name, *value] for name, value in zip(features, pca.components_.T)))
    scores, weights = fit.x_scores_, fit.x_weights_
    explained_y = (scores**2).sum(axis=0) * (fit.y_loadings_**2).sum(axis=0)
    weight_fraction = weights**2 / (weights**2).sum(axis=0)
    vip = np.sqrt(x.shape[1] * (weight_fraction @ explained_y) / explained_y.sum())
    table(out / "x-scores.tsv", ["sample", "PLS1", "PLS2"],
          ([name, *xy] for name, xy in zip(samples, scores)))
    table(out / "vip.tsv", ["feature", "VIP"], zip(features, vip))
    write_json(out / "original-fit.json", {"scikit_learn": sklearn.__version__, "numpy": np.__version__,
                                           "scipy": scipy.__version__, "iterations": fit.n_iter_})


def evaluate(inputs, run, pdf, pca_loadings, out):
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist

    features, input_samples, _ = rows(inputs / "predictors.tsv")
    _, names, scores = rows(run / "x-scores.tsv")
    _, vip_names, vip_values = rows(run / "vip.tsv")
    if names != input_samples or set(vip_names) != set(features) or scores.shape != (24, 2):
        raise ValueError("Unexpected fitted samples, features or score shape")
    _, published_names, published_values = rows(inputs / "published-vip.tsv")
    _, response_ids, response = rows(inputs / "response.tsv")
    labels = np.array([CATEGORIES[int(i)] for i in response.ravel()])
    if response_ids != names:
        raise ValueError("Fitted and response row orders differ")
    vips = dict(zip(vip_names, vip_values.ravel()))
    vip_errors = [abs(vips[f] - p) for f, p in zip(published_names, published_values.ravel())]
    points, scales = figure_points(pdf)
    assigned = []
    for cat in CATEGORIES:
        indices = np.where(labels == cat)[0]
        group = np.array([p[1:] for p in points if p[0] == cat])
        if len(group) != len(indices):
            raise ValueError(f"Class count differs from the plotted points for {cat}")
        cost = cdist(scores[indices] * scales, group[:, :2] * scales)
        queries, nearest = linear_sum_assignment(cost)
        for i, j in zip(queries, nearest):
            ix = indices[i]
            delta = scores[ix] - group[j, :2]
            assigned.append((names[ix], cat, *scores[ix], *group[j, :2], *delta,
                             float(cost[i, j]), min(group[j, 2:])))
    table(out / "figure-marker-comparisons.tsv",
          ["sample", "category", "PLS1", "PLS2", "figure_PLS1", "figure_PLS2",
           "delta1", "delta2", "centre_distance_points", "smaller_marker_half_width_points"], assigned)
    table(out / "published-vip-comparisons.tsv", ["feature", "published", "computed", "absolute_difference"],
          ((f, p, vips[f], e) for f, p, e in zip(published_names, published_values.ravel(), vip_errors)))
    report = {"markers": len(assigned), "axes_calibrated_from_printed_ticks": 2, "ticks_per_axis": 6,
              "page_points_per_PLS_unit": scales.tolist(),
              "class_constrained_minimum_distance_matching": True,
              "marker_centres_within_one_quarter_of_smaller_marker_half_width":
                  sum(bool(r[8] <= r[9]/4) for r in assigned),
              "max_marker_centre_error_page_points": max(r[8] for r in assigned),
              "min_smaller_marker_half_width_page_points": min(r[9] for r in assigned),
              "max_absolute_axis_error": np.max(np.abs([r[6:8] for r in assigned]), axis=0).tolist(),
              "published_VIP_scores": len(vip_errors), "max_absolute_VIP_error": max(vip_errors),
              "VIP_scores_within_1e-8": sum(bool(e <= 1e-8) for e in vip_errors),
              "published_top_20_set_matches": set(published_names) == set(sorted(vips, key=vips.get, reverse=True)[:20])}
    if pca_loadings is not None:
        _, published_features, expected = rows(inputs / "published-pca.tsv")
        _, calculated_features, actual = rows(pca_loadings)
        if set(calculated_features) != set(published_features) or len(calculated_features) != 100:
            raise ValueError("PCA loading features differ from the published set")
        actual_by_feature = dict(zip(calculated_features, actual))
        actual = np.array([actual_by_feature[f] for f in published_features])
        sign = np.sign((expected * actual).sum(axis=0))
        error = np.abs(expected - actual * sign)
        report["PCA_loadings"] = {
            "features": len(expected), "components": 2, "alignment_signs": sign.tolist(),
            "within_1e-9_up_to_axis_sign": int((error <= 1e-9).sum()),
            "max_absolute_difference_up_to_axis_sign": error.max(axis=0).tolist()}
        table(out / "published-pca-comparisons.tsv",
              ["feature", "published_PC1", "published_PC2", "computed_PC1", "computed_PC2", "error1", "error2"],
              ((f, *ex, *ob, *er) for f, ex, ob, er in zip(published_features, expected, actual, error)))
    write_json(out / "comparison.json", report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="action", required=True)
    prepare = modes.add_parser("prepare")
    prepare.add_argument("--workbook", type=Path, required=True)
    original = modes.add_parser("original")
    original.add_argument("--inputs", type=Path, required=True)
    compare = modes.add_parser("compare")
    compare.add_argument("--inputs", type=Path, required=True)
    compare.add_argument("--run", type=Path, required=True)
    compare.add_argument("--pdf", type=Path, required=True)
    compare.add_argument("--pca-loadings", type=Path, help="Optional two-component feature loading table")
    for p in (prepare, original, compare):
        p.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir()
    if args.action == "prepare":
        extract(args.workbook, args.out)
    elif args.action == "original":
        fit_original(args.inputs, args.out)
    else:
        evaluate(args.inputs, args.run, args.pdf, args.pca_loadings, args.out)


if __name__ == "__main__":
    main()
