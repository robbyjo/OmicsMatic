"""Recover the deposited DAVID GO chart fields and study selection from P103, Tables 7–9."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
from pathlib import Path

from emmax_study_tables import Workbook


WORKBOOK_SHA = "b96a8377080ee66d777120e2bebe794d0c2773c9c77eb9cad016a7b1674473d1"
CATEGORIES = ("GOTERM_BP_4", "GOTERM_MF_2")
GROUPS = ("ddg2p", "dnw", "denovo_novel", "no-trios_novel")
HEADER = ("Category", "Term", "Count", "%", "PValue", "Genes", "List Total", "Pop Hits",
          "Pop Total", "Fold Enrichment", "Bonferroni", "Benjamini", "FDR")
KEYS = ("count", "list_total", "pop_hits", "pop_total")


def write_table(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def sheet(book, name):
    rows = iter(book.rows(name))
    next(rows)
    index, header = next(rows)
    if index != 2:
        raise ValueError(f"Unexpected heading in {name}")
    for row_index, values in rows:
        yield row_index, {name: values.get(col, "") for col, name in header.items() if name}


def gene_rosters(book, out):
    flags = ("denovo_novel", "no-trios_novel", "known", "ddg2p", "dnw")
    sets = defaultdict(set)
    for _, r in sheet(book, "SuppTable08"):
        gene = r["gene"]
        sets["gene_with_features"].add(gene)
        for flag in flags:
            if r[flag] == "1":
                sets[flag].add(gene)
            elif r[flag] != "0":
                raise ValueError(f"Unexpected {flag} in Supplementary Table 8")
    for _, r in sheet(book, "SuppTable07"):
        gene = r["gene"]
        sets["table7_gene"].add(gene)
        if r["denovo_min_score"]:
            sets["table7_denovo"].add(gene)
        if r["no-trios_min_score"]:
            sets["table7_no_trios"].add(gene)
    write_table(out / "supplement-rosters.tsv", ("source_group", "gene"),
                ((label, gene) for label in sorted(sets) for gene in sorted(sets[label])))
    return {key: len(sets[key]) for key in (*flags, "gene_with_features", "table7_gene",
                                            "table7_denovo", "table7_no_trios")}


def prepare(workbook, out):
    with workbook.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != WORKBOOK_SHA:
            raise ValueError("The input differs from the published P103 workbook")
    out.mkdir(parents=True)
    book = Workbook(workbook)
    reports = {g: [] for g in GROUPS}
    membership = defaultdict(set)
    selected = []
    source = []
    observed_terms = set()
    counts = Counter()
    try:
        rosters = gene_rosters(book, out)
        for index, r in sheet(book, "SuppTable09"):
            category, term = r["Category"], r["Term"]
            if category not in CATEGORIES:
                continue
            if (category, term) in observed_terms:
                raise ValueError(f"Duplicate GO term at row {index}")
            observed_terms.add((category, term))
            counts[category] += 1
            source.append([index, *r.values()])
            known_count = int(r["ddg2p_Count"])
            known_bh = r["ddg2p_Benjamini"]
            if known_bh and float(known_bh) < 0.05 and known_count > 223:
                selected.append((category, term, index, known_count, known_bh))
            for group in GROUPS:
                values = [r[h] if h in ("Category", "Term", "Pop Hits", "Pop Total")
                          else r[f"{group}_{h}"] for h in HEADER]
                if not values[4]:
                    if values[5] or int(values[2]) != 0:
                        raise ValueError(f"Unscored nonempty row {index} for {group}")
                    continue
                if not all(values):
                    raise ValueError(f"Incomplete original output at row {index} for {group}")
                genes = [gene.strip() for gene in values[5].split(",")]
                if len(genes) != int(values[2]) or len(set(genes)) != len(genes):
                    raise ValueError(f"Term count and membership differ at row {index} for {group}")
                membership[group].update(genes)
                reports[group].append(values)
        write_table(out / "source-go-rows.tsv", ("excel_row", *r.keys()), source)
    finally:
        book.zip.close()
    write_table(out / "known-enriched.tsv", ("category", "term", "excel_row", "count", "benjamini"), selected)
    summaries = {}
    for group, rows in reports.items():
        write_table(out / f"{group}-chart.txt", HEADER, rows)
        write_table(out / f"{group}-margins.tsv", ("category", "term", *KEYS),
                    ((r[0], r[1], r[2], r[6], r[7], r[8]) for r in rows))
        mapped = {round(float(r[2]) * 100 / float(r[3])) for r in rows}
        if len(mapped) != 1:
            raise ValueError(f"Percent column gives inconsistent mapped group sizes for {group}")
        summaries[group] = dict(scored_rows_by_category=dict(Counter(r[0] for r in rows)),
                                population_totals_by_category={c: sorted({int(r[8]) for r in rows if r[0] == c}) for c in CATEGORIES},
                                unique_term_members=len(membership[group]), mapped_total=mapped.pop())
    receipt = dict(workbook_sha256=WORKBOOK_SHA, categories=dict(counts), source_rows=len(source),
                   reported_chart_rows=sum(map(len, reports.values())),
                   unscored_group_rows=len(source) * len(GROUPS) - sum(map(len, reports.values())),
                   workbook_rosters=rosters, groups=summaries, selected_by_category=dict(Counter(r[0] for r in selected)))
    (out / "preparation.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("workbook", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    prepare(args.workbook, args.output)
