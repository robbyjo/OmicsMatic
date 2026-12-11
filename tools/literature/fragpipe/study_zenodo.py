"""Compare the authors' Zenodo proteomics release with P133's figure and deposited FragPipe report."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import tarfile

import openpyxl
from study import compare_columns, inventory

ARCHIVE = "masspec_post_process_sgPTGES3.tar"
SHA = "31801c7d49128db7a42a03051f551a7977380c9e986d5a7b632aceb73e46cd61"
SOURCE = "https://zenodo.org/api/records/15678438/files/masspec_post_process_sgPTGES3.tar/content"
COLS = ["sgGAL4_1", "sgGAL4_2", "sgGAL4_3", "sgPTGES3_1", "sgPTGES3_2", "sgPTGES3_3"]
MEMBERS = ["22rv1_MS_data_normalized.tsv", "protein_gene_conversion.tsv", "PTGES3ko_masspec_results_ttest.tsv"]


def compare(source):
    path = source / ARCHIVE
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Unexpected Zenodo archive bytes")
    with tarfile.open(path) as archive:
        tables, hashes = [], {}
        for name in MEMBERS:
            raw = archive.extractfile("masspec_post_process_sgPTGES3/data/" + name).read()
            hashes[name] = hashlib.sha256(raw).hexdigest()
            tables.append(list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t")))
    norm, mapping, tests = tables
    if list(norm[0]) != ["ProteinID", *COLS] or len(norm) != len({r["ProteinID"] for r in norm}):
        raise ValueError("Unexpected Zenodo normalization keys")
    book = openpyxl.load_workbook(source / "p133.xlsx", read_only=True, data_only=True)
    try:
        _, _, *norm_fig = book["Proteomics data normalized"].values
        _, *stats_fig = book["Fig.3A"].values
    finally:
        book.close()
    norm_fig = unique_fig(norm_fig)
    stats_fig = unique_fig(stats_fig)

    # Retain one-to-one accessions and symbols across the full author-provided conversion table.
    proteins, genes = defaultdict(set), defaultdict(set)
    for row in mapping:
        protein, gene = row["UniProtKB_SwissProt_ID"], row["HGNC_symbol"]
        if protein and gene:
            proteins[protein].add(gene)
            genes[gene].add(protein)
    name_map = {a: next(iter(g)) for a, g in proteins.items() if len(g) == 1 and len(genes[next(iter(g))]) == 1}
    differences = []
    for row in norm:
        gene = name_map.get(row["ProteinID"])
        if gene in norm_fig:
            differences.extend(abs(float(row[col]) - published) for col, published in zip(COLS, norm_fig[gene][1:]))
    occurrences = Counter(r["Protein"] for r in tests)
    pairs = [(float(row["pvalue"]), float(stats_fig[row["Protein"]][3])) for row in tests
             if occurrences[row["Protein"]] == 1 and row["Protein"] in stats_fig and row["pvalue"] != "NA"]

    # Reuse the same permutation statistic, keyed here by primary accession for both input sources.
    with (source / "combined_protein.tsv").open(encoding="utf-8", newline="") as handle:
        report = [dict(r, Gene=r["Protein ID"]) for r in csv.DictReader(handle, delimiter="\t")]
    normalized = [[r["ProteinID"], *[r[c] for c in COLS]] for r in norm]
    by_group = inventory(source)["community_sample_assignment"]
    assignments = {}
    for suffix in ("Intensity", "MaxLFQ Intensity"):
        scores = compare_columns(report, normalized, suffix, [s["run"] for s in by_group])
        scores["eligible_accessions"] = scores.pop("genes")
        scores["shared_unique_accessions"] = scores.pop("source_gene_labels_shared_unique")
        assignments[suffix] = scores
    return {"source": SOURCE, "archive_sha256": SHA, "archive_bytes": path.stat().st_size, "member_sha256": hashes,
            "normalized_rows": len(norm), "statistic_rows": len(tests), "mapping_rows": len(mapping),
            "normalized_columns": COLS, "permutations_against_pride": assignments,
            "normalized_vs_figure": {"one_to_one_gene_pairs": len(differences)//6,
                "values": len(differences), "within_absolute_1e-5": sum(d <= 1e-5 for d in differences),
                "min_absolute_difference": min(differences), "max_absolute_difference": max(differences)},
            "p_values_vs_figure": {"unambiguous_gene_pairs": len(pairs),
                "within_relative_1e-4": sum(math.isclose(a, b, rel_tol=1e-4, abs_tol=0) for a, b in pairs)}}


def unique_fig(rows):
    labels = Counter(r[0] for r in rows)
    return {r[0]: r for r in rows if r[0] and labels[r[0]] == 1}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Reference directory including Zenodo archive, workbook, SDRF and report")
    parser.add_argument("result", type=Path, help="New output JSON")
    args = parser.parse_args()
    result = compare(args.source)
    with args.result.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
