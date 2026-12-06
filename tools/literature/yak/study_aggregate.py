"""Emit the public aggregate Yak study verification without individual genotype outputs."""
import argparse
import gzip
import json
from pathlib import Path

import openpyxl


def load(path):
    return json.loads(path.read_text())


def summarize(study, references):
    mouse = load(study / "P164-counts/comparison.json")
    human = load(study / "P235-counts/comparison.json")
    assert mouse["jar_sha256"] == human["jar_sha256"]
    s = openpyxl.load_workbook(str(references / "P164-supplement.xlsx"), data_only=True)["ST1"]
    paper_rates = {}
    for row, strain in ((3, "C57BL/6J"), (13, "CAST/EiJ")):
        values = []
        for col in range(2, 9):
            var = s.cell(row, col)
            values.append(dict(configuration=var.value, selected=var.border.left.style == var.border.right.style == "thick",
                               switch=s.cell(row + 4, col).value, hamming=s.cell(row + 5, col).value))
        assert all(0 < r["switch"] < 1 and 0 < r["hamming"] < 1 for r in values)
        assert sum(r["selected"] for r in values) == 1
        paper_rates[strain] = values
    m_eval = mouse["evaluations"]
    assert len(m_eval) == 2 and all(e["reports_byte_identical"] for e in m_eval)
    m_counts = mouse["databases"]
    assert len(m_counts) == 2 and all(k["all_keys_and_counts_equal"] for k in m_counts)
    positive = []
    for i, row in enumerate(m_eval):
        tot = row["totals"]["N"]
        correct = tot[i] / (tot[0] + tot[1])
        assert correct > .99
        positive.append(dict(assembly=row["name"], classified_markers=tot[0] + tot[1],
                             expected_strain_fraction=correct, switch=row["totals"]["W"], hamming=row["totals"]["H"]))
    hcounts = human["databases"]
    hifi = load(study / "P235-hifiasm/comparison.json")
    stats = load(study / "P235-regions/comparison.json")
    region = load(study / "P235-assembly-comparison/comparison.json")
    assert len(hcounts) == len(stats) == 6 and all(x["all_keys_and_counts_equal"] for x in hcounts)
    assert all(s["n50_rounded_agrees"] for s in stats)
    tags = []
    for tag in ("0.15.1", "0.15.2"):
        old, new = [v for v in hifi if v["tag"] == tag]
        assert old["database"] == "original" and new["database"] == "native"
        assert old["products"] == new["products"] and len(old["products"]) == 4
        tags.append(dict(tag=tag, commit=old["source_commit"], version_string=old["reported_version"],
                         version_probe_exit=old["version_probe_exit"], unchanged_sequence_gfa_files=len(old["products"])))
    source_bounds = [x["covered"] for x in region["deposited_regions"]]
    align = region["local_assemblies_vs_deposit"]
    matched = [x for x in align if x["graph_haplotype"] == x["deposited_haplotype"]]
    cross = [x for x in align if x["graph_haplotype"] != x["deposited_haplotype"]]
    def identity(rows):
        return [min(r["exact_matching_bases"] / r["alignment_columns"] for r in rows),
                max(r["exact_matching_bases"] / r["alignment_columns"] for r in rows)]
    assert len(matched) == len(cross) == 4 and min(source_bounds) > 390000
    assert all(v["target_covered"] == v["target_bp"] for v in align)
    with gzip.open(str(study / "P235-input/HG00514-HiFi.fq.gz"), "rb") as fastq:
        lines = sum(1 for _ in fastq)
    assert lines > 0 and lines % 4 == 0
    return dict(status="PASS", schema_version=1, jar_sha256=mouse["jar_sha256"],
                P164=dict(databases_compared=len(m_counts), distinct_counts_compared=sum(k["distinct"] for k in m_counts),
                          byte_identical_trio_reports=len(m_eval), fragments_compared=sum(r["record_types"]["F"] for r in m_eval),
                          paper_rate_cells=28, published_base_assembly_rates=paper_rates, historical_rates_recomputed=False,
                          validation="Complete chr19 of both versioned RagTag anchors as one-copy marker inputs, evaluated against both curated chr19 assemblies.",
                          final_chromosome_controls=positive),
                P235=dict(parental_databases_compared=6, distinct_counts_compared=sum(k["distinct"] for k in hcounts),
                          complete_count_maps_equal=True, n50_matches=len(stats), source_haplotypes=len(stats),
                          n50_rule="All submitted sequence lengths, 0.01 Mb published precision.",
                          chromosome11_query_bp=400000, deposits_with_complete_query_coverage=source_bounds.count(400000),
                          minimum_query_bp_covered=min(source_bounds), hifiasm_source_tags_compared=len(tags),
                          complete_gfa_tables_equal=True, source_tags=tags, public_child_HiFi_records=lines // 4,
                          independent_haplotype_alignments=len(align), deposited_target_coverage=1.0,
                          same_numbered_haplotype_identity_range=identity(matched), cross_haplotype_identity_range=identity(cross),
                          historical_whole_genome_phasing_recomputed=False,
                          validation="Public parental short-read counts from all three trio families, one regional child HiFi assembly at both historical source tags, six whole-deposit assembly N50s. Haplotypes retain the paper's numbering."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("study", "sources", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    a = p.parse_args()
    result = summarize(a.study, a.sources)
    with a.out.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
