"""Produce allowlisted public statuses. Numerical QC, ranges, per-library metrics and full outputs remain on the approved host."""
import argparse
import hashlib
import json
from pathlib import Path


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=("metadata","comparison"))
    p.add_argument("--private-input",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();data=json.loads(a.private_input.read_text());report={}
    if a.operation=="metadata":
        a1=data["Table_S1_cell_counts"]["celltype_dXRNA_res.0.25_harmony"]
        if a1["identical"]!=a1["cell_counts_compared"] or data["Table_S1_nuclei_counts_exact"]!=data["retained_donors"]:
            raise ValueError("The public Table S1 cell-count reconciliation did not pass; inspect private outputs.")
        means=data["Table_S1_candidate_mean_comparisons"]
        if any(means[k]["within_half_unit"]!=means[k]["n"] for k in ("avg_peaks","avg_fragments_in_peaks")):
            raise ValueError("Published Table S1 ATAC counts did not agree at its stated precision.")
        report={"status":"PASS","scope":"Author-published Supplement Table S1 count columns and Supplement Figure S2 metric attribution.",
                "author_published_sample_scope":"The article reports 68,398 retained nuclei from 39 donors, with six main liver cell types.",
                "table_S1_counts_agree_with_released_donor_and_Harmony_cell_type_labels":True,
                "table_S1_average_peaks_and_fragments_agree_at_published_rounding":True,
                "single_nucleus_method":"Figure S2 reports per-nucleus Signac quality control, including TSS enrichment against EnsDb.Hsapiens.v86 and fractions in earlier bulk-liver peaks.",
                "pseudobulk_ataqv_output_found_in_public_metadata":False,
                "scope_limit":"The public Seurat object is a post-filtered object. Field names and the figure caption do not identify historical donor-level ataqv results.",
                "public_seurat_source_sha256":data["rds_source"]["sha256"],"public_table_S1_sha256":data["supplement_table_sha256"]}
    else:
        if data["status"]!="PASS" or not data["all_original_adapter_scientific_records_exact"]:
            raise ValueError("The study qualification did not pass. Keep and inspect its private diagnostics.")
        report={"status":"PASS","source":"P187, DOI 10.1016/j.ajhg.2025.11.009; public study release GSE296875, well 1, SRR33538858.",
                "jar_sha256":data["jar_sha256"],"private_comparison_driver_sha256":data["driver_sha256"],
                "scope":"Bounded realignment of a public FASTQ prefix and reconstruction of pooled and donor-by-cell-type comparison inputs.",
                "tested_operations":["ataqv qc-original","ataqv metrics"],
                "software_checks":{"original_adapter_vs_direct_scientific_JSON":"PASS","native_alignment_counters":"PASS",
                    "native_per_peak_assignments_and_territories":"PASS","native_peak_fractions":"PASS",
                    "native_TSS_profile_and_enrichment":"PASS"},
                "historical_pseudobulk_ataqv_values_reproduced":False,
                "private_outputs":"Measured QC values, profiles, donor group assignments, score tables and complete comparisons are retained on the authorized host. The public record contains software-validation status and source/method scope."}
    report["public_status_driver_sha256"]=sha(Path(__file__))
    a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
