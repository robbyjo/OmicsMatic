"""Crosswalk public GEO gene labels from a reconstructed P192 CELLEX ESmu matrix."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
import math
from pathlib import Path


def prepare(esmu, features, symbols, coordinates, destination, audit, summary):
    with gzip.open(features, "rt") as f:
        feature_rows = list(csv.reader(f, delimiter="\t"))
    if any(len(r) not in (1, 3) or (len(r) == 3 and r[2] != "Gene Expression") for r in feature_rows):
        raise ValueError("Expected one gene label or three 10x feature columns")
    geo = {row[0]: row[1] if len(row) == 3 else row[0] for row in feature_rows}
    if len(geo) != len(feature_rows):
        raise ValueError("Duplicate GEO feature identifiers")
    labels90, labels91 = defaultdict(set), defaultdict(set)
    with symbols.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            for field in ("gene_name_optimal", "gene_name_version"):
                if row[field]:
                    labels90[row[field]].add(row["ensembl_gene_id"])
    coords = set()
    with coordinates.open() as f:
        for line in f:
            gene, chrom, start, end, strand, symbol = line.split()
            if chrom not in {str(i) for i in range(1, 23)} or gene in coords:
                raise ValueError("Expected unique autosomal v91 reference genes")
            coords.add(gene)
            labels91[symbol].add(gene)
    with gzip.open(esmu, "rt") as f:
        table = csv.reader(f, delimiter="\t")
        header = next(table)
        data = list(table)
    if header[0] != "gene_id" or len({row[0] for row in data}) != len(data):
        raise ValueError("Expected unique CELLEX gene IDs")
    decoded = []
    for row in data:
        if row[0] not in geo or len(row) != len(header):
            raise ValueError("Expression specificity has no unique matching GEO feature or irregular width")
        if any(not math.isfinite(float(x)) or not 0 <= float(x) <= 1 for x in row[1:]):
            raise ValueError("Invalid ESmu value")
        symbol = geo[row[0]]
        a, b = labels90[symbol], labels91[symbol]
        candidates = a | b
        gene = next(iter(candidates)) if len(candidates) == 1 else ""
        if row[0] in coords:
            gene = row[0]
            reason = "geo_ensembl_id"
        elif not candidates:
            reason = "no_exact_v90_or_v91_label"
        elif len(candidates) != 1:
            reason = "ambiguous_exact_labels"
        elif gene not in coords:
            reason = "v90_exact_outside_v91_coordinate_set"
        else:
            reason = "both_exact" if a and b else ("v91_exact_only" if b else "v90_exact_only")
        accepted = gene in coords and reason != "ambiguous_exact_labels"
        decoded.append((row, symbol, gene, reason, accepted))
    usage = Counter(gene for _, _, gene, _, accepted in decoded if accepted)
    counts = Counter()
    included = 0
    with destination.open("x", newline="") as f, audit.open("x", newline="") as out:
        writer = csv.writer(f, lineterminator="\n")
        log = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene"] + header[1:])
        log.writerow(["source_feature", "source_symbol", "matched_ensembl_id", "decision", "included"])
        for row, symbol, gene, reason, accepted in decoded:
            if accepted and usage[gene] != 1:
                reason, accepted = "multiple_source_labels_for_one_id", False
            counts[reason] += 1
            log.writerow([row[0], symbol, gene, reason, int(accepted)])
            if accepted:
                writer.writerow([gene] + row[1:])
                included += 1
    result = {"geo_features": len(geo), "identical_geo_id_and_symbol": sum(k == v for k,v in geo.items()),
              "specificity_rows": len(data), "v91_coordinate_genes": len(coords), "included": included,
              "excluded": len(data) - included, "policy_counts": dict(sorted(counts.items())),
              "cell_types": header[1:]}
    summary.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("esmu", "features", "symbols", "coordinates", "destination", "audit", "summary"):
        parser.add_argument("--" + field, type=Path, required=True)
    prepare(**vars(parser.parse_args()))
