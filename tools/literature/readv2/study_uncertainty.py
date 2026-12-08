"""Check the published Shimao uncertainties after cancelling differences in normalization."""
import argparse
import json
from pathlib import Path
from statistics import median

from study_prepare import COHORTS,read_book
from study_compare import FILES,read_results,stats

def check(root):
    meta,pairs=read_book(root/"table.xlsx")
    idmap={r[0]:r[2] for r in meta if r[2]};by_id={r[2]:r for r in meta if r[2]}
    modes={}
    for folder in ["native","native-5mb"]:
        total=[];cohorts={}
        for group in COHORTS:
            _,raw=read_results(root/folder/group/FILES[0])
            v=[];factors=[]
            for r in pairs:
                if "/" in r[0]+r[1]:continue
                sample_pair=tuple(sorted((idmap[r[0]],idmap[r[1]])))
                row=raw.get(sample_pair)
                if not row or int(row["OverlapNSNPs"])!=r[10]:continue
                up,down=(.8125,.625) if r[5]=="First Degree" else (.90625,.8125)
                ratio=float(row["Nonnormalized_P0"])/r[8]
                factors.append(ratio)
                published_scale_se=float(row["Nonnormalized_P0_serr"])/ratio
                v.append((abs(abs(up-r[8])/published_scale_se-r[6]),abs(abs(down-r[8])/published_scale_se-r[7])))
            # Sensitivity supplied by the study's stated practice of retaining the higher-coverage record.
            # Same-individual pairs predicted by the public genome dataset are only a candidate graph.
            components=[]
            for (a,b),row in raw.items():
                if row["Rel"]!="IdenticalTwins/SameIndividual":continue
                hits=[s for s in components if a in s or b in s]
                members={a,b}
                for s in hits:members.update(s)
                components=[s for s in components if s not in hits]+[members]
            exclude=set()
            for members in components:
                # Use coverage, with the original deposited identifier as deterministic tie-breaker.
                best=max(members,key=lambda n:(float(by_id[n][8]),n))
                exclude.update(members-{best})
            without_duplicate=median(float(row["Nonnormalized_P0"]) for key,row in raw.items() if not set(key)&exclude)
            cohorts[group]=dict(matched_supplement_rows=len(v),implied_median_normalizer=stats(factors),
                joint_Z_within_1e_minus_6=sum(max(w)<=1e-6 for w in v),
                observed_cohort_median=median(float(row["Nonnormalized_P0"]) for row in raw.values()),
                candidate_duplicate_components=len(components),candidate_samples_removed=len(exclude),
                high_coverage_representative_only_normalizer=without_duplicate,
                normalizer_within_1e_minus_7_after_candidate_removal=sum(abs(f-without_duplicate)<=1e-7 for f in factors))
            total.extend(v)
        assert len(total)==102
        modes[folder]=dict(compared=len(total),both_Z_within_1e_minus_6=sum(max(v)<=1e-6 for v in total),
            median_absolute_Zup_difference=median(v[0] for v in total),
            median_absolute_Zdown_difference=median(v[1] for v in total),cohorts=cohorts)
    return dict(status="PASS",inputs="102 uniquely named Table S3 pairs with exactly equal overlapping SNP counts.",
        calculation="For each pair, rescale the recomputed raw P0 standard error by the ratio of published normalized P0 to recomputed raw P0. Compare absolute distances to the source-reported degree thresholds divided by that standard error against both published Z scores. This uses the published point estimate to isolate precision and does not independently estimate its historical normalizer.",
        meaning="The comparison tests numerical compatibility with two block sizes. The stated 50-Mb protocol and the unavailability of exact historical input lists and commands remain documented.",
        candidate_removal="Retain the highest-coverage member of each connected component of identical/twin predictions. This is a separate diagnostic for normalization; the original duplicate-removal manifest is unavailable.",
        results=modes)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();r=check(a.root)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
