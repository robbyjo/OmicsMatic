"""Prepare the native graph inputs and read the published mouse-brain figure independently."""

import argparse
import csv
from decimal import Decimal
import json
import math
from pathlib import Path
import re

from study_references import check

TABLE = "41586_2023_6818_MOESM12_ESM.txt"
PDF = "PMC10719111.1.pdf"
BOOK = "41588_2025_2407_MOESM8_ESM.xlsx"
NOTEBOOK = "LAMs_Functional_analysis.ipynb"
REGIONS = "Isocortex OLF HPF CTXsp STR PAL TH HY MB P MY CB".split()
REGIONAL_GROUPS = [f"{region}_{cell}" for cell in ("Ex", "Inh") for region in REGIONS]


def tsv(path, columns, rows):
    with path.open("x", encoding="utf-8", newline="") as target:
        for row in (columns, *rows):
            if len(row) != len(columns):
                raise ValueError(f"Column count differs in {path}")
            fields = []
            for value in row:
                if value is None:
                    fields.append(r"\N")
                else:
                    text = str(value)
                    fields.append(text.replace("\\", "\\\\").replace("\t", r"\t").replace("\r", r"\r").replace("\n", r"\n"))
            target.write("\t".join(fields) + "\n")


def figure_labels(pdf):
    from pdfminer.high_level import extract_pages
    from pdfminer.layout import LTChar, LTTextLine

    def lines(element):
        if isinstance(element, LTTextLine):
            yield element
        elif hasattr(element, "__iter__"):
            for child in element:
                yield from lines(child)

    page, = extract_pages(str(pdf), page_numbers=[23])
    labels = []
    for line in lines(page):
        # Original PDF bottom-left coordinate system. Select the ED6b label area.
        if 390 < line.x0 < 455 and 400 < line.y0 < 450:
            chars = [c for c in line if isinstance(c, LTChar)]
            if chars and all(c.graphicstate.ncolor == (1, 0, 0) for c in chars):
                labels.extend(line.get_text().strip().split())
    if len(labels) != 8 or len(set(labels)) != 8:
        raise ValueError("The eight red labels in Extended Data Figure 6b could not be read. "
                         "Use the pinned PDF and pdfminer.six 20251230 to preserve the RGB colors.")
    return sorted(labels)


def brain(inputs, work):
    labels = figure_labels(inputs / PDF)
    with (inputs / TABLE).open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        if table.fieldnames != ["gene", "cluster", "Tyssowski_overlap", *REGIONAL_GROUPS, "Dop", "Nor", "Ser", "Chol"]:
            raise ValueError("Unexpected Table 9 columns")
        values, genes, ties = [], set(), 0
        for row in table:
            gene = row["gene"]
            if not gene or gene in genes or gene in REGIONAL_GROUPS:
                raise ValueError("Non-unique or blank graph vertex")
            genes.add(gene)
            weighted = []
            for group in REGIONAL_GROUPS:
                match = re.fullmatch(r"\d+\s+\(([-+]?\d+(?:\.\d+)?)\)", row[group].strip())
                if not match:
                    raise ValueError(f"Rank/correlation pair missing for {gene}/{group}")
                correlation = Decimal(match[1])
                if not -1 <= correlation <= 1:
                    raise ValueError(f"Invalid correlation for {gene}/{group}")
                ties += int(correlation == Decimal("0.300"))
                weighted.append(format(1.0 + float(correlation), ".17g"))
            values.append([gene, *weighted])
    tsv(work / "brain-matrix.tsv", ["name", *REGIONAL_GROUPS], values)
    tsv(work / "published-red-labels.tsv", ["name"], [[x] for x in labels])
    return {"genes": len(genes), "regions": len(REGIONAL_GROUPS), "published_cutoff_ties": ties,
            "red_figure_labels": len(labels)}


def liver(inputs, work):
    from openpyxl import load_workbook

    book = load_workbook(inputs / BOOK, read_only=True, data_only=True)
    try:
        rows = book["Fig. 4d"].values
        if tuple(next(rows)) != ("TF", "target", "importance", "names", "logfoldchanges", "pvals_adj"):
            raise ValueError("Unexpected Figure 4d header")
        edges, targets, tf_order = [], {}, {}
        for tf, target, importance, name, fold, prob in rows:
            if not isinstance(tf, str) or not tf or not isinstance(target, str) or not target or target != name:
                raise ValueError("Missing graph vertex or target/attribute-name mismatch")
            if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in (importance, fold, prob)):
                raise ValueError("Unexpected nonnumeric Figure 4d attribute")
            values = (format(fold, ".17g"), format(prob, ".17g"))
            if target in targets and targets[target] != values:
                raise ValueError(f"Incompatible expression attributes for {target}")
            targets[target] = values
            tf_order[tf] = None
            edges.append([tf, target, format(importance, ".17g")])
    finally:
        book.close()
    # Match the author's vertex_names=unique(c(edge_df$TF,edge_df$target)).
    vertices = list(dict.fromkeys([*tf_order, *targets]))
    tsv(work / "liver-edges.tsv", ["from", "to", "importance"], edges)
    tsv(work / "liver-vertices.tsv", ["name", "logfoldchanges", "pvals_adj"],
        [[v, *targets.get(v, (None, None))] for v in vertices])
    notebook = json.loads((inputs / NOTEBOOK).read_bytes())
    cells = ["".join(cell["source"]) for cell in notebook["cells"]]
    graph_code, = [cell for cell in cells if "igraph::graph_from_data_frame" in cell]
    for call in ("group_by(TF)", "top_n(50, wt=importance)",
                 "igraph::graph_from_data_frame(edge_df, directed = TRUE, vertices = vertex_df)"):
        if call not in graph_code:
            raise ValueError(f"Expected author operation is absent: {call}")
    return {"edges": len(edges), "distinct_directed_pairs": len({(a, b) for a, b, _ in edges}),
            "tf": len(tf_order), "vertices": len(vertices), "annotated_targets": len(targets)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("originals", type=Path)
    parser.add_argument("new_directory", type=Path)
    args = parser.parse_args()
    for name in (TABLE, PDF, BOOK, NOTEBOOK):
        check(args.originals / name, name)
    args.new_directory.mkdir()
    observed = {"P055": brain(args.originals, args.new_directory), "P100": liver(args.originals, args.new_directory)}
    print(json.dumps(observed, indent=2))
