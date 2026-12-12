"""Prepare the six published P003 HFFc6 structural features for t-SNE.

Usage: python p003_study.py HFF_HDS_3D_features_matrix.txt output-directory
The original table is in Zenodo record 17459402. See P003-STUDY.md.
"""
import argparse
import csv
import hashlib
import json
import math
import re
import gzip
import statistics
from collections import Counter, defaultdict
from pathlib import Path

SOURCE_SHA256 = "5b81b46492ed6831572a106d0fc7afdf478cc90eafdb7424846ed3f87f54eea3"
FEATURES = ("rad", "laf80", "transab", "rg", "spd", "icp")
LABELS = ("RAD", "LAF", "TransAB", "RG", "SpD", "ICP")


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def prepare(source, out):
    if digest(source) != SOURCE_SHA256:
        raise ValueError("The public HFFc6 multimodal matrix does not match the pinned SHA-256")
    with source.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    loci = {}
    counts = Counter()
    spins = {}
    for row in rows:
        key = (row["chr"], int(row["start"]), int(row["end"]))
        if key[1] < 0 or key[1] >= key[2]:
            raise ValueError(f"Invalid interval {key}")
        counts[key] += 1
        spins.setdefault(key, []).append(row["SPIN"])
        if key in loci:
            for name in (*FEATURES, "saf", "laf60", "laf85"):
                if row[name] != loci[key][name]:
                    raise ValueError(f"Conflicting value for {key}, column {name}")
        else:
            loci[key] = row

    ids = [f"{chrom}:{start}-{end}" for chrom, start, end in loci]
    matrix = [tuple(float(r[f]) for f in FEATURES) for r in loci.values()]
    if any(not math.isfinite(x) for row in matrix for x in row):
        raise ValueError("Nonfinite value in the six study features")
    columns = list(zip(*matrix))
    means = [math.fsum(c) / len(c) for c in columns]
    scales = [math.sqrt(math.fsum((x - m) ** 2 for x in c) / len(c))
              for c, m in zip(columns, means)]
    if any(x <= 0 for x in scales):
        raise ValueError("Constant feature")
    out.mkdir(parents=True, exist_ok=True)
    raw = out / "HFFc6-features.tsv"
    normalized = out / "HFFc6-features-z.tsv"
    metadata = out / "HFFc6-loci.tsv"
    table(raw, ("id", *LABELS), ((i, *(r[f] for f in FEATURES)) for i, r in zip(ids, loci.values())))
    table(normalized, ("id", *LABELS),
          ((i, *((x - m) / sd for x, m, sd in zip(row, means, scales))) for i, row in zip(ids, matrix)))
    table(metadata, ("id", "chr", "start", "end", "SAF", "domain", "SPIN_labels", "source_rows"),
          ((i, *k, row["saf"], row["domain"], "|".join(spins[k]), counts[k])
           for i, (k, row) in zip(ids, loci.items())))
    cli = out / "HFFc6-features-cli.tsv"
    table(cli, ("sample", *LABELS), ((i, *(r[f] for f in FEATURES)) for i, r in zip(ids, loci.values())))
    domain = out / "HFFc6-domain-features-cli.tsv"
    table(domain, ("sample", *LABELS),
          ((i, *(r[f] for f in FEATURES)) for i, r in zip(ids, loci.values()) if r["domain"] == "domain"))
    summary = {
        "source_sha256": SOURCE_SHA256, "source_rows": len(rows), "unique_loci": len(loci),
        "rows_per_locus_histogram": dict(sorted(Counter(counts.values()).items())),
        "chromosome_counts": dict(Counter(k[0] for k in loci)),
        "domain_counts": dict(Counter(r["domain"] for r in loci.values())),
        "source_columns": FEATURES, "features": LABELS,
        "column_means": means, "column_population_standard_deviations": scales,
        "feature_ranges": [[min(c), max(c)] for c in columns],
        "zero_count_by_feature": dict(zip(LABELS, (c.count(0.) for c in columns))),
        "row_order": "first deposited occurrence of each chr, start, end",
        "products": {p.name: {"bytes": p.stat().st_size, "sha256": digest(p)}
                     for p in (raw, normalized, metadata, cli, domain)}
    }
    (out / "P003-STUDY-PREPARATION.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8")


def quartiles(values):
    return statistics.quantiles(values, n=4, method="inclusive")[::2]


def exon_lengths(gtf):
    """Return hg38 GENCODE v29 symbol mappings and nonoverlapping exonic lengths."""
    intervals = defaultdict(list)
    names = {}
    with gzip.open(gtf, "rt", encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, _, _, attrs = line.rstrip().split("\t")
            if feature != "exon":
                continue
            gid = re.search(r'gene_id "([^"]+)"', attrs).group(1)
            symbol = re.search(r'gene_name "([^"]+)"', attrs).group(1)
            names[gid] = symbol
            intervals[(gid, chrom)].append((int(start), int(end)))
    lengths = Counter()
    for (gid, _), parts in intervals.items():
        last = 0
        for start, end in sorted(parts):
            if end > last:
                lengths[gid] += end - max(start - 1, last)
                last = end
    id_count = Counter(names.values())
    id_by_symbol = {symbol: gid for gid, symbol in names.items() if id_count[symbol] == 1}
    return names, lengths, id_by_symbol


def quantify_replicates(refs):
    names, lengths, id_by_symbol = exon_lengths(refs / "gencode.v29.annotation.gtf.gz")
    counts = []
    source_stats = {}
    for fid in ("4DNFI5MR6C3G", "4DNFIF3H5ZCH"):
        with (refs / (fid + ".tsv")).open() as stream:
            source = {r["gene_id"]: float(r["expected_count"]) for r in csv.DictReader(stream, delimiter="\t")
                      if r["gene_id"].startswith("ENSG")}
        scale = 1e9 / math.fsum(source.values())
        normalized = {name: scale * source[gid] / lengths[gid] for name, gid in id_by_symbol.items() if gid in source}
        counts.append(normalized)
        source_stats[fid] = {"human_feature_rows": len(source), "expected_count_sum": math.fsum(source.values()),
                             "matched_exact_gtf_ids": len(names.keys() & source.keys()), "usable_symbols": len(normalized)}
    with gzip.open(refs / "GSE75748_bulk_cell_type_ec.csv.gz", "rt") as stream:
        rows = list(csv.DictReader(stream))
    for col in ("HFF_rep1", "HFF_rep2", "HFF_rep3"):
        raw = {r[""]: float(r[col]) for r in rows}
        if len(raw) != len(rows):
            raise ValueError("Nonunique GEO row names")
        scale = 1e9 / math.fsum(raw.values())
        normalized = {name: scale * value / lengths[id_by_symbol[name]] for name, value in raw.items()
                      if name in id_by_symbol}
        counts.append(normalized)
        source_stats[col] = {"source_symbols": len(raw), "expected_count_sum": math.fsum(raw.values()),
                             "usable_symbols": len(normalized)}
    return counts, source_stats


def verify_gene_sources(refs):
    provenance = {
        "gene-sources.json": "959f72207afa6985ae760a128f704851a25e36868ebfeacafed932d99f76d7e1",
        "h1-source-provenance.json": "3c04e3d0b7117560a363c1dc85c7271285f9ac6722dc097eb23c5daff3e618aa",
    }
    for name, expected in provenance.items():
        manifest_path = refs / name
        if digest(manifest_path) != expected:
            raise ValueError(f"Unexpected source manifest {name}")
        for record in json.loads(manifest_path.read_text(encoding="utf-8")):
            if digest(refs / record["name"]) != record["sha256"]:
                raise ValueError(f"Unexpected source bytes for {record['name']}")


def enhancer_group_sizes(refs):
    """Group sizes for the companion enhancer-count plot, Extended Data 7f."""
    results = {}
    for cell, published in (("HFFc6", (1259, 79)), ("H1ESC", (1262, 86))):
        with (refs / (cell + "_saf_gene.csv")).open() as stream:
            rows = list(csv.DictReader(stream))
        with (refs / (cell + ".human-housekeeping.txt")).open() as stream:
            housekeeping = {line.split("\t")[1] for line in stream}
        by_symbol = {r["gene_name"]: float(r["saf"]) for r in rows}
        q1, q3 = quartiles([float(r["saf"]) for r in rows])
        matched = housekeeping & by_symbol.keys()
        observed = [sum(by_symbol[g] > q3 for g in matched), sum(by_symbol[g] < q1 for g in matched)]
        results[cell] = {"published_high_low": published, "observed_high_low": observed,
                         "row_weighted_SAF_q1_q3": [q1, q3], "matched_housekeeping": len(matched),
                         "exact_group_sizes": observed == list(published)}
    return results


def summarize_classes(refs, out):
    """Sensitivity reconstruction from public counts; the article omits lengths and replicate pooling."""
    verify_gene_sources(refs)
    with (refs / "HFFc6_saf_gene.csv").open() as fp:
        gene_rows = list(csv.DictReader(fp))
    with (out / "HFFc6-loci.tsv").open() as fp:
        loci = {r["id"]: r for r in csv.DictReader(fp, delimiter="\t")}
    by_gene = {}
    genes_at = defaultdict(set)
    deposited_labels = defaultdict(list)
    for r in gene_rows:
        locus = f"{r['chr']}:{r['start']}-{r['end']}"
        saf = float(r["saf"])
        if saf != float(loci[locus]["SAF"]):
            raise ValueError("Different structural and deposited gene-table SAF for " + locus)
        deposited_labels[r["SAF_stratified_label"]].append(saf)
        symbol = r["gene_name"]
        genes_at[locus].add(symbol)
        if symbol:
            record = locus, saf, r["SAF_stratified_label"]
            if symbol in by_gene and record != by_gene[symbol]:
                raise ValueError("Conflicting gene assignment: " + symbol)
            by_gene[symbol] = record
    domain = {loc for loc, r in loci.items() if r["domain"] == "domain"}
    if domain != set(genes_at):
        raise ValueError("Unexpected mismatch between domain regions and author gene table")
    if any("" in v and len(v) > 1 for v in genes_at.values()):
        raise ValueError("Both named and unnamed genes in one region")
    empty = sorted(k for k, v in genes_at.items() if v == {""})
    table(out / "HFFc6-author-unlabelled-gene-regions.tsv", ("sample",), ((k,) for k in empty))
    hk = {r.split("\t")[1] for r in (refs / "HFFc6.human-housekeeping.txt").read_text().splitlines()}
    estimates, source_stats = quantify_replicates(refs)
    all_saf = quartiles([float(r["SAF"]) for r in loci.values()])
    domain_saf = quartiles([float(loci[k]["SAF"]) for k in domain])
    def sf(saf, cut):
        return "I" if saf > cut[1] else "II" if saf < cut[0] else "middle"
    primary_members = []
    expression_rows = []
    comparisons = {}
    for name, exprs, complete in (("five_available", estimates, False), ("five_complete", estimates, True),
                                  ("two_4dn", estimates[:2], False), ("three_geo", estimates[2:], False)):
        syms = set.union(*(set(e) for e in exprs))
        if complete:
            syms = set.intersection(*(set(e) for e in exprs))
        averaged = {g: statistics.mean([e[g] for e in exprs if g in e]) for g in syms}
        pos = [v for v in averaged.values() if v > 0]
        lo, hi = quartiles(pos)
        expr = {g: ("high" if v > hi else "low" if 0 < v < lo else "other") for g, v in averaged.items()}
        cell_counts = {}
        for gene in sorted(expr):
            expression = expr[gene]
            if expression == "other" or gene not in by_gene:
                continue
            locus, saf, deposited = by_gene[gene]
            if name == "five_available":
                expression_rows.append((gene, locus, expression, int(gene in hk), averaged[gene],
                                        sum(gene in e for e in exprs)))
                if expression == "high" and sf(saf, all_saf) in ("I", "II"):
                    primary_members.append((locus, sf(saf, all_saf), gene, int(gene in hk)))
            for method, cat in (("all_loci_quartiles", sf(saf, all_saf)), ("domain_quartiles", sf(saf, domain_saf)),
                                ("source_table_labels", {"High_SAF":"I", "Low_SAF":"II", "Medium_SAF":"middle"}[deposited])):
                group = cell_counts.setdefault(method, {}).setdefault(expression, {}).setdefault(cat, [0, 0])
                group[0] += 1
                group[1] += int(gene in hk)
        comparisons[name] = {
            "symbols": len(syms), "positive_symbols": len(pos), "RPKM_q1_q3": [lo, hi],
            "all_quantified": {level: [sum(k == level for k in expr.values()),
                                        sum(expr.get(g) == level for g in hk)] for level in ("high","low")},
            "counts_mapped_to_released_gene_loci": cell_counts,
        }
    table(out / "HFFc6-reconstructed-classes.tsv", ("sample","group","gene","housekeeping"), primary_members)
    table(out / "HFFc6-reconstructed-expression.tsv",
          ("gene","sample","expression","housekeeping","RPKM","available_replicates"), expression_rows)
    summary = {
        "companion_ED7f": enhancer_group_sizes(refs),
        "published_Fig4f_high_SAF_genes_and_housekeeping": [2275, 846],
        "published_Fig4f_low_SAF_genes_and_housekeeping": [659, 123],
        "published_ED6m_high_genes_and_housekeeping": [6097, 1707],
        "published_ED6m_low_genes_and_housekeeping": [6084, 0],
        "gene_table_rows": len(gene_rows), "unique_gene_symbols": len(by_gene), "gene_table_regions": len(genes_at),
        "regions_without_listed_gene": len(empty), "named_gene_regions": len(genes_at) - len(empty),
        "hk_symbols_in_companion_list": len(hk), "input_processing": source_stats,
        "all_loci_SAF_q1_q3": all_saf, "domain_SAF_q1_q3": domain_saf,
        "gene_table_row_weighted_SAF_q1_q3": quartiles([float(r["saf"]) for r in gene_rows]),
        "deposited_label_SAF_range": {k: [min(v),max(v)] for k, v in deposited_labels.items()},
        "expression_and_SAF_comparisons": comparisons,
        "products": {n: {"bytes": (out / n).stat().st_size, "sha256": digest(out / n)} for n in
                     ("HFFc6-reconstructed-classes.tsv","HFFc6-reconstructed-expression.tsv",
                      "HFFc6-author-unlabelled-gene-regions.tsv")}
    }
    (out / "P003-STUDY-GENE-COMPARISON.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--gene-references", type=Path, help="Directory of restored gene and expression sources")
    args = parser.parse_args()
    prepare(args.source, args.output)
    if args.gene_references:
        summarize_classes(args.gene_references, args.output)
