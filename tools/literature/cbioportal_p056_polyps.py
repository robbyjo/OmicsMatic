"""Audit the HTAN polyp mutation denominator and compare native output with raw cBioPortal MAF."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t"))


def prepare(native_dir, gene_panel_matrix, output):
    output.mkdir(parents=True, exist_ok=False)
    matrix = read(gene_panel_matrix)
    assert set(r["mutations"] for r in matrix) == {"WXS", "NA"}
    exomes = {r["SAMPLE_ID"] for r in matrix if r["mutations"] == "WXS"}
    members = read(native_dir / "case-list-members.tsv")
    c = "crc_hta11_htan_2021_sequenced"
    assert exomes == {r["sample_id"] for r in members if r["case_list_id"] == c}
    clinical = {r["SAMPLE_ID"]: r for r in read(native_dir / "clinical-samples.tsv")}
    assert {r["SAMPLE_ID"] for r in matrix} == clinical.keys()
    dataset = native_dir / "source" / "data_mutations.txt"
    raw = read(dataset)
    calls = [r for r in raw if r["Hugo_Symbol"] == "CTNNB1"]
    assert calls == read(native_dir / "profiles/mutations.tsv")
    assert all(r["Entrez_Gene_Id"] == "1499" and r["Variant_Classification"] == "Missense_Mutation"
               and r["FILTER"] == "PASS" and r["Tumor_Sample_Barcode"] in exomes for r in calls)
    carriers = {r["Tumor_Sample_Barcode"] for r in calls}
    patients = {clinical[k]["PATIENT_ID"] for k in exomes}
    carrier_patients = {clinical[k]["PATIENT_ID"] for k in carriers}
    tally = Counter(r["HGVSp_Short"] for r in calls)
    assert (len(exomes), len(patients), len(carriers), len(carrier_patients)) == (30, 28, 3, 3)
    assert tally == {"p.T41A": 2, "p.A13S": 1}
    with (output / "profiled-samples.tsv").open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("sample_id",))
        writer.writerows((k,) for k in sorted(exomes))
    report = {
        "study": "crc_hta11_htan_2021", "pmid_of_source_cohort": "34910928",
        "source_file_sha256": hashlib.sha256(dataset.read_bytes()).hexdigest(),
        "gene_panel_matrix_sha256": hashlib.sha256(gene_panel_matrix.read_bytes()).hexdigest(),
        "study_specimens": len(clinical), "study_people": len({r["PATIENT_ID"] for r in clinical.values()}),
        "profiled_polyps": len(exomes), "profiled_people": len(patients), "CTNNB1_carrier_polyps": len(carriers),
        "CTNNB1_carrier_people": len(carrier_patients), "source_maf_rows": len(raw), "CTNNB1_maf_rows": len(calls),
        "specimen_percent": 100 * len(carriers) / len(exomes), "participant_percent": 100 * len(carrier_patients) / len(patients),
        "protein_change_counts": dict(tally), "T41A_only_percent": 100 * tally["p.T41A"] / len(exomes),
        "profiled_polyp_types": dict(Counter(clinical[k]["POLYP_TYPE"] for k in exomes)),
        "profiled_cohort": dict(Counter(clinical[k]["COHORT"] for k in exomes)),
        "gene_test_evidence": "30 WXS entries exactly match the sequenced case list. Per-site callable bases are unavailable.",
    }
    (output / "polyp-mutation-summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("native_retrieval", "gene_panel_matrix", "new_output"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    prepare(args.native_retrieval, args.gene_panel_matrix, args.new_output)
