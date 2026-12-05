"""Export only aggregate fit, hard-call and posterior comparison statistics for one completed P039 assay."""
import argparse
import json
from pathlib import Path

from p039_run import COHORTS
from p039_study import assay

POSTERIOR = ("direct_regions","packaged_regions","common_region_identifiers","regions_with_same_genes_and_cells",
             "regional_mean_probability_values","regional_mean_probability_max_abs_difference","regional_mean_probability_mean_abs_difference",
             "cell_probability_values","cell_probability_max_abs_difference","cell_probability_mean_abs_difference",
             "cell_region_decisions_compared","differing_modal_cell_states","differing_cell_normal_probability_above_half",
             "differing_removeCNV_normal_region_decisions","normal_state","normal_probability_threshold")


def build(work,cohort,jar_sha):
    # The private study gate checks native objects, the complete assay and both execution records.
    verified=assay(work,cohort,jar_sha)
    fit=json.loads((work/(cohort+"-r40-comparison.json")).read_bytes())
    figures=json.loads((work/"P039-FIGURES.json").read_bytes())["sets"][cohort]
    paper=json.loads((work/"P039-INPUTS.json").read_bytes())
    calls={}
    for stage,prefix in (("pre_bayesian","17_HMM_pred"),("bayesian_filtered","HMM_CNV_predictions.")):
        calls[stage]={}
        for kind in ("regions","genes"):
            hits=[value for name,value in fit["hmm_comparisons"].items() if name.startswith(prefix)
                  and name.endswith(".pred_cnv_"+kind+".dat")]
            if len(hits)!=1: raise ValueError("Unrecognized native call tables")
            item=hits[0]
            calls[stage][kind]=dict(original_rows=item["rows_direct"],packaged_rows=item["rows_packaged"],
                                    same_records=item["same_records"],same_bytes=item["same_bytes"])
    posterior=fit["bayesian_posterior"]
    if posterior["status"]!="compared matched original posterior regions":
        raise ValueError("Missing paired posterior comparison")
    numeric={k:posterior[k] for k in POSTERIOR}
    if not all(isinstance(x,(int,float)) for x in numeric.values()):
        raise ValueError("Posterior aggregate must contain only numerical summaries")
    return dict(paper="P039",doi=paper["doi"],public_assay=cohort,published_figure_panel=figures["panel"],
                infercnv_version="1.3.3",R_version="4.0.5",jar_sha256=jar_sha,seed=3241,threads=4,
                fitted_matrix=dict(genes=fit["fitted_genes"],cells=fit["fitted_cells"],values=fit["measured_values"],
                                   nonidentical_values=fit["numerical_compare"]["unequal_values"],
                                   largest_absolute_difference=fit["numerical_compare"]["max_absolute_difference"],
                                   exact_axis_ids=fit["exact_axis_ids"],exact_gene_order=fit["exact_gene_order"],
                                   exact_reference_and_tumour_group_membership=fit["exact_reference_and_tumour_membership"]),
                hard_calls=calls,all_original_hmm_tables_byte_identical=fit["all_hmm_tables_identical"],
                posterior_probabilities_and_decisions=numeric,
                chromosome6_aggregate=dict(genes=fit["chromosome6_genes"],
                                           original_tumour1_minus_tumour2=fit["fitted_chr6"]["direct_tumour1_minus_tumour2"],
                                           packaged_tumour1_minus_tumour2=fit["fitted_chr6"]["packaged_tumour1_minus_tumour2"],
                                           both_match_published_direction=fit["fitted_chr6"]["figure_direction_matches_both"]),
                private_paired_comparison_sha256=verified["direct_vs_packaged_comparison_sha256"],
                interpretation="Fitted expression values and exported HMM calls are assessed separately from estimated posterior probabilities and modal states in independent MCMC runs. The historical paper supplies a figure-level direction; its original fitted matrix and cell-level calls were not available.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",required=True,type=Path)
    p.add_argument("--cohort",required=True,choices=sorted(COHORTS))
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    result=build(args.work.resolve(strict=True),args.cohort,args.jar_sha256)
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2);f.write("\n")
