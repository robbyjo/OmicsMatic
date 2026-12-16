"""Compare deposited DAVID memberships, group scores and figure with independent calculations."""
import argparse
import csv
import itertools
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path


def read(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def audit(tables, independent, margins):
    rows = read(tables / "terms.tsv")
    genes = read(tables / "signature.tsv")
    clusters = read(tables / "clusters.tsv")
    raw = {row["sheet_row"]: row for row in read(independent / "probabilities.tsv")}
    figure = json.loads((independent / "figure.json").read_text(encoding="utf-8"))
    assert len(rows) == len(raw) and len(figure["bars"]) == 10
    mapped_totals = Counter()
    totals = Counter()
    members, gene_sets, group_p = {}, defaultdict(set), defaultdict(list)
    ease, mass, bonferroni = [], [], []
    exact_prob, original_prob, fold_diff, percent_diff = [], [], [], []
    aligned_counts = 0
    with margins.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "term", "count", "list_total", "pop_hits", "pop_total", "cluster"])
        for row in rows:
            match = raw[row["sheet_row"]]
            members_here = {t.strip() for t in row["Genes"].split(",")}
            term = row["Term"]
            if term in members and members[term] != members_here:
                raise ValueError(f"Conflicting duplicate membership in {term}")
            members[term] = members_here
            group = int(row["cluster"])
            gene_sets[group].update(members_here)
            n, list_total, pop_hits, pop_total = (int(row[k]) for k in (
                "Count", "List Total", "Pop Hits", "Pop Total"))
            mapped = round(100 * n / float(row["%"]))
            mapped_totals[mapped] += 1
            totals[(list_total, pop_total)] += 1
            aligned_counts += len(members_here) == n
            percent_diff.append(abs(100 * n / mapped - float(row["%"])))
            fold_diff.append(abs(float(match["fold_enrichment"]) - float(row["Fold Enrichment"])))
            orig = float(row["PValue"])
            exact = float(match["exact_ease"])
            ease.append(abs(math.log10(exact / orig)))
            mass.append(abs(math.log10(float(match["mass_at_reduced_hits"]) / orig)))
            exact_prob.append(exact)
            original_prob.append(orig)
            group_p[group].append(orig)
            sidak = -math.expm1(5855 * math.log1p(-orig)) if orig < 1 else 1.0
            bonferroni.append(abs(sidak - float(row["Bonferroni"])))
            writer.writerow([row["Category"], row["Term"], n, list_total, pop_hits, pop_total, group])
    assert set(mapped_totals) == {615} and set(totals) == {(568, 19554)}
    roster = {row["gene"] for row in genes}
    annotated = set.union(*members.values())
    marked = {row["gene"] for row in genes if row["neurogenesis"] == "Yes"}
    top_names = sorted({row["Term"] for row in rows if int(row["cluster"]) <= 10})
    overlaps = []
    for a, b in itertools.combinations(top_names, 2):
        common = len(members[a].intersection(members[b]))
        combined = len(members[a].union(members[b]))
        overlaps.append((common, combined))
    group_scores = []
    for row in clusters:
        group = int(row["cluster"])
        reported = float(row["score"])
        computed = statistics.mean(-math.log10(p) for p in group_p[group])
        group_scores.append({"rank": group, "terms": len(group_p[group]), "source_score": reported,
                             "from_all_published_term_p": computed, "absolute_difference": abs(reported - computed)})
    unmatched = [r for r in group_scores if r["absolute_difference"] > 1e-10]
    return {
        "study": {"paper": "P098", "doi": "10.1038/s41588-026-02745-1", "software": "DAVID 6.8",
                  "release_output": "Supplementary Table 6; GOTERM_BP_ALL", "imaged_panel": "Figure 2j"},
        "signature": {"unique_submitted_symbols": len(roster), "completely_enumerated_term_occurrences": aligned_counts,
                      "union_deposited_term_symbols": len(annotated), "union_matching_submission_symbols": len(annotated & roster),
                      "submission_symbols_outside_deposited_terms": len(roster - annotated),
                      "deposited_term_symbols_absent_from_literal_input": len(annotated - roster),
                      "mapped_total_inferred_from_percent": list(mapped_totals)[0], "bp_list_total": 568,
                      "bp_population_total": 19554, "rank4_members": len(gene_sets[4]),
                      "neurogenesis_flags": len(marked), "rank4_source_flag_symmetric_difference": len(gene_sets[4] ^ marked)},
        "term_statistics": {"occurrences": len(rows), "unique_terms": len(members), "cluster_count": len(clusters),
                            "percentage_max_absolute_difference": max(percent_diff), "fold_max_absolute_difference": max(fold_diff),
                            "base_r_exact_ease_log10_ratio_tolerance": 1e-7,
                            "base_r_exact_ease_agree": sum(d <= 1e-7 for d in ease),
                            "base_r_single_mass_agree": sum(d <= 1e-7 for d in mass),
                            "base_r_exact_ease_max_absolute_log10_ratio": max(ease),
                            "base_r_exact_ease_max_absolute_difference": max(abs(a - b) for a, b in zip(exact_prob, original_prob)),
                            "bonferroni_sidak_inferred_tests": 5855, "bonferroni_sidak_max_absolute_difference": max(bonferroni),
                            "full_tested_bh_family_available": False},
        "source_score_consistency": {"tolerance": 1e-10, "agree_all": len(group_scores) - len(unmatched),
                                     "agree_first_ten": 10 - sum(r["rank"] <= 10 for r in unmatched),
                                     "disagreements": unmatched},
        "top_ten_jaccard": {"unique_terms": len(top_names), "unordered_term_pairs": len(overlaps),
                            "edges_given_strict_threshold": sum(2 * a > b for a, b in overlaps),
                            "pairs_exactly_at_threshold": sum(2 * a == b for a, b in overlaps),
                            "interpretation": "Computed from the source memberships using the paper's >0.5 rule. The authors' node/edge files were not supplied in Table 6."},
        "figure": figure,
        "bounds": ["The deposited term rows and memberships do not specify all tested terms, the complete 6.8 annotation map, or a known run configuration.",
                   "Reported 6.8 EASE values and the exact reduced one-sided hypergeometric tail can differ.",
                   "Four published group scores differ from the negative log geometric mean of their deposited term probabilities."],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("tables", "independent", "margins", "report"):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    result = audit(a.tables, a.independent, a.margins)
    with a.report.open("x", encoding="utf-8") as target:
        json.dump(result, target, indent=2, ensure_ascii=False)
        target.write("\n")
