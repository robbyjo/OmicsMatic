# SPDX-License-Identifier: GPL-3.0-or-later
"""Read Figure 5 from the specified public NCBI PDF and compare its marker ranks with Java.

The PDF is not redistributed. Lee et al., Nature, doi:10.1038/s41586-025-09573-z (CC BY 4.0).
All coordinates, inferred groups and diagnostics here are independent reconstructions.
"""
import argparse
import csv
import hashlib
import json
import re
import statistics
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pypdf
from scipy.stats import rankdata, spearmanr

PDF_SHA = "f07ac228fbb77f48f81100b5250cfd09b731958b0bd013eaf913734e7375d678"


def key(name):
    return tuple(sorted(name.split("-")))


def extract(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA:
        raise ValueError("Unexpected PDF edition. Check the exact NCBI source and SHA-256.")
    s = pypdf.PdfReader(pdf).pages[8].get_contents().get_data().decode("latin1")
    # The byte positions are specific to this content stream. Read point and bar
    # geometry in PDF units before transformation into the displayed data scales.
    j = s.index("(AD\x1fDLBD)")
    pts = re.findall(r"1 0 0 1 ([\d.]+) ([\d.]+) cm\n0 0 m\n0 [ .\d]+ [ .\d]+ 1\.2\d+ [ .\d]+ 1\.2\d+ c", s[:j])
    labels = [v.replace("\x1f", "-") for v in re.findall(r"\(([A-Z]+\x1f[A-Z]+)\)Tj", s[j:j+575])]
    f = {key(n): (float(x), (float(y) - 411.88449)/157.0155) for n, (x, y) in zip(labels, pts, strict=True)}
    ticks = []
    for text in re.findall(r"2\.828\d+ [\d.]+ [\d.]+ Tm\n(.+)\nET", s[225500:241750]):
        name = "".join(re.findall(r"\(([^()]*)\)", text)).replace("\x96", "-")
        if "-" in name:
            ticks.append(key(name))
    bars = sorted((float(x), float(h)) for x, h in re.findall(r"([\d.]+) 427\.26[\d.]+ 5\.271 ([\d.-]+) re", s))
    d = {n: h/86.52 for n, (_, h) in zip(ticks[:15], bars, strict=True)}
    e = {n: [] for n in ticks[15:]}
    markers = re.findall(r"1 g\nq\n1 0 0 1 ([\d.]+) ([\d.]+) cm\n0 0 m\n\.171 0 \.335 \.068 \.457 \.189 c", s[266900:])
    for x, y in markers:
        col = (float(x) - 192.778)/5.1452
        assert abs(col - round(col)) < .11 and 0 <= round(col) < len(e)
        e[ticks[15 + round(col)]].append((float(y) + .646 - 426.7869)/106.173)
    assert len(f) == len(d) == 15 and f.keys() == d.keys() and len(e) == 28 and len(markers) == 743
    assert all(len(v) == (26 if "PD" in k or "Tau" in k else 27) for k, v in e.items())
    assert np.array_equal(rankdata([d[k] for k in f]), rankdata([x for x, y in f.values()]))
    # Panel g labels are ordered vertically. The markers in e have no individual
    # labels. Aligning the two drawing orders is an exploratory assumption only.
    text = s[12850:13700].split("\nET")[0]
    labels = ["".join(re.findall(r"\(([^()]*)\)", line)) for line in text.splitlines() if line.endswith(("Tj", "TJ"))]
    bars = re.findall(r"519\.419006347 ([\d.]+) ([\d.]+) 3\.686 re\nf", s[10500:12800])
    g = {labels[round((float(y)-397.766)/4.094)]: float(w)/48.537 for y, w in bars}
    assert len(g) == len(labels) == 27 and list(g)[7] == "EN_L5_ET"
    return d, e, f, g


def audit(java, jar, pdf, path):
    d, e, f, g = extract(pdf)
    genetic = [d[p] for p in d]
    mean = [statistics.mean(e[p]) for p in d]
    median = [statistics.median(e[p]) for p in d]
    figure = [f[p][1] for p in d]
    delta = max(abs(x-y) for x, y in zip(mean, figure))
    # Spearman depends on ranks. Report the maximum position residual separately
    # because the panels use different scales and rounded vector geometry.
    assert np.array_equal(rankdata(mean), rankdata(figure))
    assert abs(spearmanr(genetic, figure).statistic - 169/280) < 1e-12
    assert not np.array_equal(rankdata(median), rankdata(figure))
    x = {}
    for pair, points in e.items():
        values = points.copy()
        if len(values) == 26:
            values.insert(7, None)
        x[pair] = dict(zip(g, values, strict=True))
    with (path/"genetic.tsv").open("w", newline="") as a, (path/"expression.tsv").open("w", newline="") as b:
        ga, ex = (csv.writer(file, delimiter="\t") for file in (a, b))
        ga.writerow(["trait1", "trait2", "rg"])
        ex.writerow(["assay", "trait1", "trait2", "rho"])
        for pair, value in d.items():
            ga.writerow([*pair, value])
        for pair, values in x.items():
            for name, value in values.items():
                ex.writerow([name, *reversed(pair), "NA" if value is None else value])
    subprocess.run([java, "-jar", jar, "ldsc-tools", "rg-expression", "--traits", "AD,DLBD,PD,FTD,SCZ,BD",
                    "--correlations", "genetic.tsv", "--expression", "expression.tsv",
                    "--missing", "available", "--assay-pairs", "available", "--out", "study"], cwd=path, check=True)
    def read(name):
        with (path/"study"/name).open(encoding="utf8", newline="") as file:
            return list(csv.DictReader(file, delimiter="\t"))
    summary = read("concordance.tsv")
    assert len(summary) == 29 and all(row["status"] == "OK" for row in summary)
    for row in read("pairs.tsv"):
        values = e[tuple(sorted([row["trait1"], row["trait2"]]))]
        assert int(row["assays_available"]) == len(values)
        assert abs(float(row["mean"]) - statistics.mean(values)) < 1e-12
        assert abs(float(row["median"]) - statistics.median(values)) < 1e-12
    def rho(values):
        return float(spearmanr(genetic, values, nan_policy="omit").statistic)
    def observed(name):
        return np.array([np.nan if x[p][name] is None else x[p][name] for p in d])
    values = {name: rho(observed(name)) for name in g}
    for row in summary:
        scope, name = row["scope"], row["assay"]
        expected = values[name] if scope == "assay" else rho(mean if scope == "mean" else median)
        assert abs(float(row["spearman_rho"]) - expected) < 1e-12
        assert int(row["pairs_used"]) == (10 if name == "EN_L5_ET" else 15)
    # Separate diagnostic on copies. Never use reassigned pairs in a reported result.
    # The 26 complete sets allow a vectorized check of all 210 ordered single substitutions.
    names = [n for n in g if n != "EN_L5_ET"]
    raw = np.array([observed(n) for n in names])
    candidates = [(i, j) for i in range(15) for j in range(15) if i != j]
    variants = np.repeat(raw[None, :, :], len(candidates), axis=0)
    for k, (i, j) in enumerate(candidates):
        variants[k, :, i] = raw[:, j]
    ranks = rankdata(variants, axis=2) - 8
    score = (ranks @ (rankdata(genetic)-8)) / (np.linalg.norm(ranks, axis=2) * np.sqrt(280))
    errors = np.max(abs(score - [g[n] for n in names]), axis=1)
    hits = [candidates[k] for k in np.flatnonzero(errors < 1e-4)]
    assert len(hits) == 1
    i, j = hits[0]
    held_out = observed("EN_L5_ET")
    held_out[i] = held_out[j]
    err = max(float(errors.min()), abs(rho(held_out)-g["EN_L5_ET"]))
    assert err < .0001
    return dict(pdf_sha256=PDF_SHA, figure_page=9, displayed_pairs=len(e), visible_points=sum(map(len, e.values())),
                selected_pairs=len(d), selected_points=sum(len(e[k]) for k in d), software_pypdf=pypdf.__version__,
                figure5f=rho(figure), mean=rho(mean), median=rho(median), max_mean_difference=delta,
                assumed_order=list(g), inferred_subclass_rho=values, plotted_bars=g,
                discrepancies=sum(abs(values[n]-g[n]) > .0001 for n in g),
                sensitivity_only=dict(replaced=list(d)[i], donor=list(d)[j], candidates=len(candidates),
                                      matching=len(hits), max_difference=err),
                scope="PDF marker reconstruction only. Subclass assignments inferred from drawing order. "
                      "A substitution is a diagnostic, not evidence of its cause.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        result = audit(args.java, args.jar.resolve(), args.pdf, Path(temp))
    result["jar_sha256"] = hashlib.sha256(args.jar.read_bytes()).hexdigest()
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
