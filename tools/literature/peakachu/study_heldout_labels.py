"""Evaluate held-out chr21 PLAC pairs against distance- and count-matched unlabelled contacts."""
import argparse
import csv
import json
from pathlib import Path
import cooler
import numpy as np
from scipy.spatial import cKDTree


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["map","peak-labels","binned-labels","transfer","holdout","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    args=p.parse_args()
    c=cooler.Cooler(str(args.map))
    res=int(c.binsize)
    assert res==5000 and list(c.chromnames)==["chr21"]
    counts=c.matrix(balance=False,sparse=True).fetch("chr21").tocsr()
    def anchors(file):
        with file.open() as f:
            return [tuple(int(row[i]) for i in [1,2,4,5]) for row in csv.reader(f,delimiter="\t") if row[0]==row[3]=="chr21"]
    source=anchors(args.peak_labels)
    fixed=anchors(args.binned_labels)
    accepted={}
    eligible_empty=outside=0
    for s1,e1,s2,e2 in source:
        if not 7*res<=s2-s1<=4000000:
            outside+=1
            continue
        best=0
        key=None
        for i in range(s1//res,(e1+res-1)//res):
            for j in range(s2//res,(e2+res-1)//res):
                v=counts[i,j]
                if v>best:
                    best,key=int(v),(i,j)
        if key is None:
            eligible_empty+=1
        elif 7<=key[1]-key[0]<=300:
            accepted[key]=best
        else:
            outside+=1
    positives=sorted(accepted)
    known=positives+[(s1//res,s2//res) for s1,e1,s2,e2 in fixed]
    tree=cKDTree(known)
    rng=np.random.default_rng(30021)
    controls={}
    for key in positives:
        i,j=key
        observed=accepted[key]
        diag=counts.diagonal(j-i)
        xs=np.flatnonzero((diag>=observed/2) & (diag<=observed*2))
        cand=np.column_stack((xs,xs+(j-i)))
        dist,_=tree.query(cand,p=np.inf)
        cand=cand[dist>2]
        rng.shuffle(cand)
        ranks=np.argsort(np.abs(np.log2(diag[cand[:,0]]/observed)),kind="stable")
        controls[key]=[tuple(row) for row in cand[ranks[:5]]]
    report={"chromosome":"chr21","source_peak_anchored_rows":len(source),"source_fixed_bin_rows":len(fixed),
        "distinct_positive_centers":len(positives),"outside_distance_bound_rows":outside,
        "eligible_empty_windows":eligible_empty,"positive_centers_with_controls":sum(bool(x) for x in controls.values()),
        "control_pairs_across_strata":sum(map(len,controls.values())),"seed":30021,
        "scope":"Peak-anchored component as proxy labels. Held-out chr21 labels were excluded from training and the distance prior.",
        "controls":"Same separation, closest raw count within a factor of two; tie order seeded. Excludes source peak centers and published 5-kb calls within two bins. Unlabelled contacts can contain real loops.",
        "fits":{}}
    for label,folder in {"published_transfer_model":args.transfer,"new_chromosome_held_out_model":args.holdout}.items():
        scores={}
        with (folder/"scores.bedpe").open() as f:
            for row in csv.reader(f,delimiter="\t"):
                scores[int(row[1])//res,int(row[4])//res]=float(row[6])
        def score(key):
            return scores.get(key,.5)
        wins=[]
        for pos,cts in controls.items():
            if cts:
                wins.append(np.mean([float(score(pos)>score(ct))+.5*float(score(pos)==score(ct)) for ct in cts]))
        report["fits"][label]={
            "positive_centers_strictly_above_0_5":sum(x in scores for x in positives),
            "positive_centers_at_or_above_probability":{str(t):sum(score(x)>=t for x in positives) for t in [.8,.9,.95]},
            "censored_pairwise_concordance_equal_positive_weight":float(np.mean(wins)),
            "source_score_floor":"Both members get a tie when neither exceeds the scorer's 0.5 output threshold."}
    args.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
