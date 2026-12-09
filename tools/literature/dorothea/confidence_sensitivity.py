"""Check P169 gene annotations across the DoRothEA confidence cutoffs."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

DATA = {
    "global": ("fdfc5928e0b46d8e0b28f77ce71796117234f912cd94eeb8d852ae674fca9d4f", 454504),
    "pancancer": ("f5b2151fcad41e9dbc9cf058c999d1c60a6a2b75ce2a33f0101964c58948cb52", 213230),
}
LEDGER_SHA = "b7befa3b82bd44949af0e664ad0e8d719eafa65948ec555140121d2732afa3f4"
LEVELS = "ABCDE"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def queries(path):
    if sha(path) != LEDGER_SHA:
        raise ValueError("The published identifier ledger changed")
    with path.open(encoding="utf8", newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["query_set"] == "figure4"]
    raw = {row["published_gene_or_tf"] for row in rows}
    resolved = {row["resolved_symbol"] for row in rows if row["original_status"] != "not_found"}
    if len(rows) != len(raw) or (len(raw), len(resolved)) != (208, 205) or "NA" in resolved:
        raise ValueError("Unexpected Figure 4 query set")
    return raw, resolved


def read_context(path, context, relevant):
    expected_hash, expected_count = DATA[context]
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as handle:
        observed_hash = hashlib.file_digest(handle, "sha256").hexdigest()
    if observed_hash != expected_hash:
        raise ValueError(f"Wrong human-{context} source bytes")
    edges = {}
    counts = Counter()
    with opener(path, "rt", encoding="utf8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames != ["tf", "confidence", "target", "mor"]:
            raise ValueError("Unexpected original resource schema")
        for row in rows:
            pair = (row["tf"], row["target"])
            grade, mode = row["confidence"], float(row["mor"])
            if grade not in tuple(LEVELS) or mode not in (-1, 1):
                raise ValueError(f"Unrecognized tier or mode in {context}")
            counts[grade] += 1
            if pair[0] in relevant or pair[1] in relevant:
                if pair in edges:
                    raise ValueError(f"Duplicate source pair {pair}")
                edges[pair] = (grade, int(mode))
    if sum(counts.values()) != expected_count:
        raise ValueError("Incomplete regulon table")
    return edges, dict(sorted(counts.items()))


def summarize(edges, genes, cutoff):
    touching = {p: v for p, v in edges.items() if v[0] <= cutoff and (p[0] in genes or p[1] in genes)}
    both = {p: v for p, v in touching.items() if p[0] in genes and p[1] in genes}
    regulators = {tf for tf, target in touching if tf in genes}
    targets = {target for tf, target in touching if target in genes}
    counts = {"query_symbols": len(genes), "at_least_one_endpoint": len(touching),
              "one_endpoint_only": len(touching) - len(both), "both_endpoints": len(both),
              "both_endpoint_nodes": len({g for pair in both for g in pair}),
              "positive_both": sum(v[1] == 1 for v in both.values()),
              "negative_both": sum(v[1] == -1 for v in both.values()),
              "query_as_tf": len(regulators), "query_as_target": len(targets),
              "query_in_either_role": len(regulators | targets)}
    return counts, both


def overlap(a, b):
    shared = a.keys() & b.keys()
    union = a.keys() | b.keys()
    return {"shared_directed_pairs": len(shared), "union_directed_pairs": len(union),
            "jaccard": len(shared) / len(union) if union else None,
            "unique_to_global": len(a) - len(shared), "unique_to_pancancer": len(b) - len(shared),
            "same_sign": sum(a[k][1] == b[k][1] for k in shared),
            "different_sign": sum(a[k][1] != b[k][1] for k in shared),
            "same_grade": sum(a[k][0] == b[k][0] for k in shared)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ledger", type=Path, required=True)
    parser.add_argument("--human-global", type=Path, required=True)
    parser.add_argument("--human-pancancer", type=Path, required=True)
    args = parser.parse_args()
    raw, resolved = queries(args.ledger)
    contexts = {}
    networks = {}
    for context, path in (("global", args.human_global), ("pancancer", args.human_pancancer)):
        edges, grades = read_context(path, context, raw | resolved)
        levels = {}
        networks[context] = {}
        for cutoff in LEVELS:
            original_counts, original_pairs = summarize(edges, raw, cutoff)
            resolved_counts, resolved_pairs = summarize(edges, resolved, cutoff)
            levels[cutoff] = {"as_published": original_counts, "resolved": resolved_counts,
                              "both_endpoint_pairs_gained_by_resolution": len(resolved_pairs.keys() - original_pairs.keys()),
                              "both_endpoint_pairs_lost_by_resolution": len(original_pairs.keys() - resolved_pairs.keys())}
            networks[context][cutoff] = resolved_pairs
        contexts[context] = {"source_sha256": DATA[context][0], "single_grade_rows": grades,
                             "cumulative_cutoffs": levels}
    comparison = {c: overlap(networks["global"][c], networks["pancancer"][c]) for c in LEVELS}
    output = {"paper": "P169", "doi": "10.1038/s41588-024-01900-w",
              "analysis": "DoRothEA human regulon annotation of published Figure 4 genes",
              "reference": "Bioconductor DoRothEA 1.16.0 signed human tables, unchanged in 1.26.0",
              "figure4_ledger_sha256": LEDGER_SHA, "program_sha256": sha(Path(__file__)),
              "raw_symbols": len(raw), "resolved_symbols": len(resolved),
              "contexts": contexts, "cross_context_both_endpoints_on_resolved_query": comparison}
    print(json.dumps(output, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
