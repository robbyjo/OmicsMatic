"""Validate original DAVID 6.8 export import and independent rescoring through the normal CLI."""
import argparse
import csv
import hashlib
import json
import math
import statistics
import subprocess
from collections import Counter, defaultdict
from pathlib import Path


def records(path):
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def validate(jar, java, rscript, tables, independent, target):
    target.mkdir(parents=True, exist_ok=False)
    read_dir, score_dir, direct = (target / n for n in ("reader", "rescore", "direct-reader"))
    commands = [
        [rscript, "--vanilla", Path(__file__).with_name("david_p098_original.R"),
         tables / "david-6.8-clusters.txt", direct],
        [java, "-jar", jar, "david", "read-clusters-original", "--input", tables / "david-6.8-clusters.txt",
         "--rscript", rscript, "--out", read_dir, "--no-config", "--no-log"],
        [java, "-jar", jar, "david", "rescore", "--input", independent / "margins.tsv",
         "--mapped-total", "615", "--out", score_dir, "--no-config", "--no-log"],
    ]
    for i, cmd in enumerate(commands, 1):
        with (target / f"command-{i}.log").open("x") as log:
            subprocess.run([str(v) for v in cmd], stdout=log, stderr=subprocess.STDOUT, check=True)
    src, src_cl = records(tables / "terms.tsv"), records(tables / "clusters.tsv")
    actual, actual_cl = records(read_dir / "clustermembers.tsv"), records(read_dir / "clusters.tsv")
    assert len(src) == len(actual) and len(src_cl) == len(actual_cl)
    direct_equal = {f: digest(direct / f) == digest(read_dir / f) for f in ("clusters.tsv", "clustermembers.tsv")}
    assert all(direct_equal.values())
    numeric_max = defaultdict(float)
    strings_exact = 0
    for expected, output in zip(src, actual):
        assert expected["cluster"] == output["cluster_index"]
        for name, value in output.items():
            if name == "cluster_index":
                continue
            if name in {"Category", "Term", "Genes"}:
                assert value == expected[name]
                strings_exact += 1
            else:
                baseline = float(expected[name])
                assert math.isclose(float(value), baseline, rel_tol=2e-14, abs_tol=1e-300)
                numeric_max[name] = max(numeric_max[name], abs(float(value) - baseline))
    terms_per_group = Counter(row["cluster"] for row in src)
    score_difference = []
    for expected, actual_score in zip(src_cl, actual_cl):
        assert expected["cluster"] == actual_score["cluster_index"] and terms_per_group[expected["cluster"]] == int(actual_score["terms"])
        score_difference.append(abs(float(expected["score"]) - float(actual_score["enrichment_score"])))
    assert max(score_difference) < 1e-10
    qt = records(score_dir / "chart.tsv")
    chart = {(r["category"], r["term"]): r for r in qt}
    assert len(qt) == len(chart) == len({(s["Category"], s["Term"]) for s in src})
    controls = {row["sheet_row"]: row for row in records(independent / "probabilities.tsv")}
    errors = defaultdict(list)
    pair = lambda r: (r["cluster"], r["Category"], r["Term"])
    cluster_terms = {(r["cluster"], r["category"], r["term"]): r for r in records(score_dir / "clusters.tsv")}
    assert len(cluster_terms) == len(src) and set(cluster_terms) == {pair(s) for s in src}
    group_log = defaultdict(list)
    for s in src:
        c = chart[s["Category"], s["Term"]]
        for key, original_key in [("count", "Count"), ("list_total", "List Total"),
                                  ("pop_hits", "Pop Hits"), ("pop_total", "Pop Total")]:
            assert int(c[key]) == int(s[original_key])
        assert c["benjamini"] == c["bonferroni_sidak"] == "NA"
        independent_row = controls[s["sheet_row"]]
        for key, reference in [("ease_p", "exact_ease"), ("fisher_p", "exact_fisher"),
                               ("jackknife_mass_p", "mass_at_reduced_hits")]:
            errors[key].append(abs(math.log10(float(c[key]) / float(independent_row[reference]))))
        errors["fold_enrichment"].append(abs(float(c["fold_enrichment"]) - float(s["Fold Enrichment"])))
        errors["percent"].append(abs(float(c["percent"]) - float(s["%"])))
        errors["native_vs_historical_ease_log10"].append(abs(math.log10(float(c["ease_p"]) / float(s["PValue"]))))
        group_log[s["cluster"]].append(-math.log10(float(independent_row["exact_ease"])))
    group_score_max = max(abs(float(c["enrichment_score"]) - statistics.mean(group_log[key[0]]))
                          for key, c in cluster_terms.items())
    assert group_score_max < 1e-8 and all(max(errors[k]) < 1e-8 for k in ("ease_p", "fisher_p", "jackknife_mass_p"))
    report = {
        "package_sha256": digest(jar),
        "reader": {"historical_saved_report": "P098 Supplementary Table 6; paper reports DAVID 6.8; exact annotation release unresolved", "offline_client": "RDAVIDWebService 1.28.0",
                   "groups": len(actual_cl), "term_occurrences": len(actual), "original_text_cells_exact": strings_exact,
                   "numeric_elementwise_tolerance_relative": 2e-14, "numeric_cells_checked": len(numeric_max) * len(actual),
                   "largest_absolute_numeric_difference_by_field": dict(numeric_max),
                   "max_reported_score_difference": max(score_difference), "direct_adapter_byte_identity": direct_equal},
        "native": {"supplied_margin_occurrences": len(src), "unique_chart_terms": len(qt),
                   "source_cluster_memberships_preserved": len(cluster_terms), "groups_scored": len(group_log),
                   "numeric_differences": {k: max(v) for k, v in errors.items()},
                   "independent_exact_group_score_max_absolute_difference": group_score_max,
                   "original_ease_matches_at_log10_tolerance_1e_7": sum(
                       e <= 1e-7 for e in errors["native_vs_historical_ease_log10"]),
                   "comparison_basis": "Base R full reduced upper tail and boundary probability; source-assigned groups.",
                   "adjustments_unavailable_for_partial_family": ["benjamini", "bonferroni_sidak"]},
    }
    with (target / "P098-PACKAGED.json").open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--rscript", required=True)
    for key in ("tables", "independent", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    validate(args.jar.resolve(), args.java, args.rscript, args.tables.resolve(), args.independent.resolve(), args.out.resolve())
