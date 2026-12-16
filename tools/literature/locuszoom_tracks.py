"""Prepare public UCSC track slices and compare their coordinates with native plot outputs."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def load_pair(gene_json, rate_json):
    genes = json.loads(gene_json.read_bytes())
    rates = json.loads(rate_json.read_bytes())
    for field in ("genome", "chrom", "start", "end"):
        if genes[field] != rates[field]:
            raise ValueError("Track slices differ on " + field)
    return genes, rates


def prepare(genes, rates, target):
    target.mkdir(exist_ok=False)
    columns = "name2 name chrom strand txStart txEnd cdsStart cdsEnd exonCount exonStarts exonEnds".split()
    write_tsv(target / "genes.tsv", ["geneName"] + columns[1:],
              ([entry[column] for column in columns] for entry in genes["refGene"]))
    columns = ["chrom", "start", "end", "value"]
    write_tsv(target / "rates.tsv", ["chrom", "chromStart", "chromEnd", "value"],
              ([entry[column] for column in columns] for entry in rates[rates["track"]]))


def compare(genes, rates, output):
    begin, end = int(genes["start"]) + 1, int(genes["end"])
    reference_genes = []
    expected_boxes = 0
    for row in genes["refGene"]:
        if row["txEnd"] < begin or row["txStart"] >= end:
            continue
        starts = list(map(int, row["exonStarts"].rstrip(",").split(",")))
        stops = list(map(int, row["exonEnds"].rstrip(",").split(",")))
        assert len(starts) == len(stops) == row["exonCount"]
        exons = ",".join(f"{a + 1}-{b}" for a, b in zip(starts, stops))
        reference_genes.append((row["name2"], row["name"], row["strand"], row["txStart"] + 1, row["txEnd"],
                                max(begin, row["txStart"] + 1), min(end, row["txEnd"]), exons))
        for a, b in zip(starts, stops):
            expected_boxes += max(a + 1, begin) <= min(b, end)
            expected_boxes += max(a + 1, row["cdsStart"] + 1, begin) <= min(b, row["cdsEnd"], end)
    actual_genes = [(r["gene"], r["transcript"], r["strand"], int(r["transcript_first"]), int(r["transcript_last"]),
                     int(r["visible_first"]), int(r["visible_last"]), r["exons_first_last"])
                    for r in rows(output / "genes.tsv")]
    assert Counter(reference_genes) == Counter(actual_genes)
    reference_rates = [(r["start"] + 1, r["end"], max(begin, r["start"] + 1), min(end, r["end"]), float(r["value"]))
                       for r in rates[rates["track"]] if r["end"] >= begin and r["start"] < end]
    actual_rates = [(int(r["first"]), int(r["last"]), int(r["visible_first"]), int(r["visible_last"]),
                     float(r["recombination_cM_per_Mb"])) for r in rows(output / "recombination.tsv")]
    assert sorted(reference_rates) == actual_rates
    svg = ET.parse(output / "region.svg")
    ns = {"s": "http://www.w3.org/2000/svg"}
    gene_group = svg.find(".//s:g[@id='gene-track']", ns)
    assert gene_group is not None
    assert len(gene_group.findall(".//s:rect", ns)) == expected_boxes
    assert Counter(x.text for x in gene_group.findall(".//s:title", ns)) == Counter(
        f"{g}  {t}  {st}" for g, t, st, *_ in reference_genes)
    rate_group = svg.find(".//s:g[@id='recombination-track']", ns)
    assert rate_group is not None
    step = rate_group.findall("s:path", ns)[-1].attrib["d"]
    ordered = sorted(reference_rates)
    gaps = sum(left[3] + 1 < right[2] for left, right in zip(ordered, ordered[1:]))
    assert step.count("M") == 1 + gaps
    assert step.count("V") == len(ordered) - 1 - gaps
    assert step.count("H") == 2 * len(ordered) - 1 - gaps
    points = rows(output / "points.tsv")
    return {"assembly": genes["genome"], "chromosome": genes["chrom"], "interval_1based": [begin, end],
            "transcripts": len(reference_genes), "gene_symbols": sorted({r[0] for r in reference_genes}),
            "SVG_exon_and_CDS_rectangles": expected_boxes, "rate_intervals": len(reference_rates),
            "observed_rate_gaps": gaps, "maximum_rate_cM_per_Mb": max(r[-1] for r in reference_rates),
            "association_records": len(points), "gene_tables_exact": True, "rate_tables_exact": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("prepare", "compare"))
    parser.add_argument("gene_json", type=Path)
    parser.add_argument("rate_json", type=Path)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    genes, rates = load_pair(args.gene_json, args.rate_json)
    if args.operation == "prepare":
        prepare(genes, rates, args.directory)
    else:
        print(json.dumps(compare(genes, rates, args.directory), indent=2))


if __name__ == "__main__":
    main()
