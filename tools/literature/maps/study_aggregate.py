"""Combine the two paper checks; retain distinctions between published coordinates and new model fits."""
import argparse
import json
from pathlib import Path


def report(sources,study,chromdir):
    chr21=json.loads((chromdir/"comparison.json").read_text())
    original=json.loads((study/"P003-unions/comparison.json").read_text())
    glia=json.loads((study/"P046-glia.json").read_text())
    span=json.loads((study/"P003-chr21-range.json").read_text())
    assert chr21["status"]=="PASS" and len(chr21["command_exits"])==8 and not any(chr21["command_exits"].values())
    assert all(r["author_only_rows"]==r["regenerated_only_rows"]==0 for r in original.values())
    assert glia["all_four_published_counts_equal"] and glia["original_anchor_peaks"]==glia["paper_anchor_peaks"] and glia["original_anchor_2kb_bins"]==glia["paper_anchor_2kb_bins"]
    for r in glia["published_arcs"].values():
        assert r["browser_records"]==2*r["paper_loops"]
        assert r["scores_consistent_with_fdr_below_0_01"]==r["reciprocal_arc_pairs"] and not r["interaction_sets"].get("NOT",0)
    # Check all calls to the science stages in both deposited scripts against the official Arima wrapper.
    science=[]
    for n in ["P046-canonical-arima.sh","P046-replicate.sh","P046-merged.sh"]:
        lines=[x.strip() for x in (sources/n).read_text().splitlines()]
        calls=[x for x in lines if x.startswith(("python $cwd/MAPS/","Rscript $cwd/MAPS/","Rscript $cwd/utils/bedpe2tabix.R"))]
        assert len(calls)==5
        science.append(calls)
    assert science[0]==science[1]==science[2]
    def without_comments(n):
        return [v.strip() for v in (sources/n).read_text().splitlines() if v.strip() and not v.strip().startswith("#")]
    assert without_comments("P046-ijuric-regression.r")==without_comments("P046-Hu-regression.r")
    settings=dict(bin_size=2000,range_bp=2000000,negative_log10_fdr=2,filter_file="None",
                  mapq=30,short_distance_cutoff=1000,model="pospoisson",replicate_sex_chromosomes="NA",
                  merged_vRG_sex_chromosomes="X",original_source_version="Arima-MAPS_v2.0.sh",
                  exact_historical_checkout_known=False,exact_five_invocations_match_official_wrapper=True,
                  hu_ijuric_active_regression_lines_identical=True,
                  unfetched_covariates="The author wrapper points to hg38_F_GC_M_arima_2Kb_el.txt. The official HuMingLab Arima tree supplies 5, 10, 25 and 40 kb for hg38.")
    glia.update(author_settings=settings,original_output_access=dict(processed_nemo_manifest_available=True,
         processed_original_fields_anonymous_http=403,all_four_public_browser_tracks_available=True,historical_complete_refit=False),
         reported_interaction_counts={cell:r["paper_loops"] for cell,r in glia["published_arcs"].items()})
    return dict(schema_version=1,status="PASS",jar_sha256=chr21["jar_sha256"],
                P003=dict(published_MAPS_inputs={c:r["original_MAPS_10kb_rows"] for c,r in original.items()},
                          hybrid_union=original,chromosome_control=chr21,source_range=span,
                          source_MAPS_version_reported=False,historical_study_refit=False),
                P046=glia)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["sources","study","chromdir","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    result=report(a.sources,a.study,a.chromdir)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
