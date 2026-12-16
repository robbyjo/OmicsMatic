"""Recover only the two published aggregate P098 tables required for DAVID validation."""
import argparse
import csv
import hashlib
import json
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

TAG = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
INPUT_SHA256 = "7870835088d62e7d892d8915eb975b8e3c646c932dc3bee0d2406218162f5870"


def extract_rows(book, sheet, strings):
    root = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
    for row in root.iter(TAG + "row"):
        values = {}
        for cell in row.iter(TAG + "c"):
            value = cell.findtext(TAG + "v")
            if value is not None:
                key = re.fullmatch(r"([A-Z]+)[0-9]+", cell.attrib["r"])[1]
                values[key] = strings[int(value)] if cell.get("t") == "s" else value
        if values:
            yield int(row.attrib["r"]), values


def write_table(path, records):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(records)


def prepare(workbook, output):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != INPUT_SHA256:
        raise ValueError("Expected the original P098 supplement MOESM4.")
    output.mkdir(parents=True, exist_ok=False)
    with ZipFile(workbook) as book:
        strings = ["".join(item.itertext())
                   for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        genes = list(extract_rows(book, 5, strings))
        clusters = list(extract_rows(book, 6, strings))
    assert genes[1][1] == {"A": "Gene", "B": "Cluster", "C": "Neurogenesis"}
    names = [cells["A"] for _, cells in genes[2:]]
    assert len(names) == len(set(names)) == 666
    write_table(output / "signature.tsv", [["sheet_row", "gene", "chromatin_cluster", "neurogenesis"]]
                + [[i, row["A"], row["B"], row["C"]] for i, row in genes[2:]])
    write_table(output / "genes.txt", [[name] for name in names])
    source_columns = ["Category", "Term", "Count", "%", "PValue", "Genes", "List Total",
                      "Pop Hits", "Pop Total", "Fold Enrichment", "Bonferroni", "Benjamini", "FDR"]
    letters = "ABCDEFGHIJKLM"
    summaries = []
    terms = []
    export = []
    cluster = None
    for i, cells in clusters[1:]:
        label = cells["A"]
        if label.startswith("Annotation Cluster "):
            cluster = int(label.split()[-1])
            match = re.fullmatch(r"Enrichment Score:\s*([0-9.Ee+-]+)", cells["B"])
            if cluster != len(summaries) + 1 or not match:
                raise ValueError(f"Unexpected cluster record at row {i}")
            summaries.append([i, cluster, match[1]])
            if export:
                export.append([])
            export.append([label, cells["B"]])
        elif label == "Category":
            assert [cells[letter] for letter in letters] == source_columns
            export.append(source_columns)
        else:
            assert cluster and label == "GOTERM_BP_ALL"
            raw = [cells[letter] for letter in letters]
            terms.append([i, cluster] + raw)
            export.append(raw)
    write_table(output / "clusters.tsv", [["sheet_row", "cluster", "score"]] + summaries)
    write_table(output / "terms.tsv", [["sheet_row", "cluster"] + source_columns] + terms)
    write_table(output / "david-6.8-clusters.txt", export)
    public_cells = {term[3] for term in terms}
    result = {"submitted_distinct_symbols": len(set(names)), "annotation_clusters": len(summaries),
              "term_occurrences": len(terms), "distinct_terms": len(public_cells),
              "chromatin_clusters": dict(Counter(row["B"] for _, row in genes[2:])),
              "neurogenesis_flags": dict(Counter(row["C"] for _, row in genes[2:])),
              "source_sha256": INPUT_SHA256}
    (output / "extraction.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    prepare(args.workbook, args.output)
