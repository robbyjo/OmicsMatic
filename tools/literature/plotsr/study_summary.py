"""Write aggregate study evidence; retain full sequence, alignment and geometry outputs at the analysis site."""
import argparse
import json
from pathlib import Path


CHROMOSOME_FIELDS=("status","jar_sha256","syri_table_rows","minimum_bp","exit_codes","render_dimensions_pixels",
                   "direct_and_packaged_pixels_exact","complete_original_blocks_exact","homolog_lengths_and_groups_exact",
                   "native_svg_block_coordinate_labels_exact","blocks","type_counts")
FIGURE_FIELDS=("figure","published_types","reconstructed_types","unpaired_figure_blocks","unpaired_native_blocks",
               "linear_scale_points_per_Mb","axis_zero_points","physical_tolerance_points","physical_tolerance_bp",
               "coordinate_endpoints_compared","endpoints_within_tolerance","max_absolute_error_bp","comparison_policy")
WORKBOOK_FIELDS=("source","source_sha256","nearctic_queries","reference_scaffold_labels","event_rows","species_type_strata",
                 "all_autosomal_count_strata_exact","all_larger_than_10kb_strata_exact","size_rule",
                 "endpoint_spans_different_from_reported_size_rows","coordinate_derived_10kb_strata_exact","event_classes")


def select(folder,name,fields):
    data=json.loads((folder/name).read_text())
    return {k:data[k] for k in fields}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("study_directory",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args();root=a.study_directory
    def chromosome(label):
        row=select(root,"validated-"+label+"/comparison.json",CHROMOSOME_FIELDS)
        if (row["status"]!="PASS" or any(row["exit_codes"].values())
                or not all(row[k] for k in CHROMOSOME_FIELDS[6:10])):
            raise ValueError("Incomplete original or packaged chromosome comparison: "+label)
        return row
    def figure(filename):
        row=select(root,filename,FIGURE_FIELDS)
        row["matched_blocks"]=row["coordinate_endpoints_compared"]//4
        assert 4*row["matched_blocks"]==row["coordinate_endpoints_compared"]
        return row
    bat=chromosome("bat-nearctic");grape1=chromosome("grape1");grape19=chromosome("grape")
    assert bat["jar_sha256"]==grape1["jar_sha256"]==grape19["jar_sha256"]
    workbook=select(root,"P066-WORKBOOK.json",WORKBOOK_FIELDS)
    assert workbook["all_autosomal_count_strata_exact"] and workbook["all_larger_than_10kb_strata_exact"]
    diagnostic=select(root,"grape1-original-joined/diagnostics.json",
                      ("direct_exit","upstream_error","selected_syntenic_blocks","emitted_figure"))
    out={"status":"PASS","status_scope":"Original and packaged plotsr on three independently regenerated chromosomes. Historical panel discrepancies are retained below.",
         "jar_sha256":bat["jar_sha256"],"plotsr_release":"1.0.0",
         "preparation":{"minimap2":"2.21","samtools":"1.10","SyRI":"1.6.3","preset":"asm5 --eqx --cs -r2k","syri_seed":1},
         "studies":{"P066":{"chromosomes":{"V25":bat},"published_figure":figure("P066-FIGURE.json"),
                            "released_event_table":workbook,"historical_full_figure_reproduced":False},
                    "P109":{"chromosomes":{"chr1":grape1,"chr19":grape19},"published_figure":figure("P109-FIGURE.json"),
                            "original_chr1_join_diagnostic":diagnostic,"historical_full_figure_reproduced":False}}}
    with a.out.open("x") as f:json.dump(out,f,indent=2,allow_nan=False);f.write("\n")


if __name__=="__main__":
    main()
