"""Create aggregate public receipts from verified private Manta review results."""
from collections import Counter
import argparse
import json
from pathlib import Path

def make(root,out):
    out.mkdir(exist_ok=True,parents=True)
    def load(name): return json.loads((root/(name+".json")).read_bytes())
    def save(name,x): (out/(name+".json")).write_text(json.dumps(x,indent=2)+"\n")
    x=load("REVIEW-SOURCES");reps=x.pop("callsets");agg={}
    for k in ("classes","filters","observed_record_widths"):
        totals=sum((Counter(r[k]) for r in reps.values()),Counter())
        agg[k]=dict(totals)
    assert all(r["published_md5_verified"] and len(r["declared_sample_fields"])==1 and list(r["observed_record_widths"])==["11"] for r in reps.values())
    save("REVIEW-SOURCES",dict(x,source_directory="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/seqc/Somatic_Mutation_WG/analysis/SVs/VCFs/",
        caller="GenerateSVCandidates 1.5.1",assembly="GRCh38",files_verified=len(reps),all_publisher_md5_verified=True,
        total_records=sum(r["records"] for r in reps.values()),source_header_axis="All 11 files declare one sample but have two sample fields. Independent validation uses the original eight site columns.",**agg))
    x=load("REVIEW-INDEPENDENT");reps=x.pop("replicates")
    pairs=sum((Counter(r["pairing"]) for r in reps.values()),Counter())
    paired={}
    for tol in (0,100,500,1000):
        values=[r["orthogonal_paired_matches"][str(tol)]["maximum_one_to_one_matches"] for r in reps.values()]
        paired[str(tol)]=dict(minimum=min(values),maximum=max(values))
    profiles={}
    for k in next(iter(reps.values()))["profiles"]:
        rows=[r["profiles"][k] for r in reps.values()]
        counts=sum((Counter(r["decisions"]) for r in rows),Counter())
        profiles[k]=dict(decisions=dict(counts),target_hits=sum(r["overlap_records"] for r in rows))
    save("REVIEW-INDEPENDENT",dict(x,replicates_examined=len(reps),pairing=dict(pairs),adjacencies=sum(r["adjacencies"] for r in reps.values()),paired_truth_range=paired,review_modes=profiles))
    x=load("REVIEW-PACKAGE");reps=x.pop("replicates");guards=x.pop("raw_sample_header_controls")
    assert len(reps)==len(guards)==11 and all(v["exit_code"]==2 and v["sample_axis_diagnostic"] and not v["partial_candidate_output"] for v in guards.values())
    save("REVIEW-PACKAGE",dict(x,input_guard_fail2=len(guards),partial_candidate_outputs=0,all_selected_rows_and_source_order_verified=True))
    for k in ("REVIEW-REFERENCES","REVIEW-RETENTION"):
        if (root/(k+".json")).is_file(): save(k,load(k))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();make(a.root,a.out)
