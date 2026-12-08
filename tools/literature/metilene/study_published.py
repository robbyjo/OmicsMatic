"""Recheck Table S8 as a selected release; emit its counts and original-scale metilene fields."""
import argparse,csv,hashlib,json,math,statistics
from decimal import Decimal
from pathlib import Path

def interval(v):
    x=Decimal(v)
    half=Decimal("0.5")*Decimal(10)**(x.adjusted()-1)
    return x-half,x+half

def audit(root):
    src=root/"refs/S8-region-statistics.tsv"
    assert hashlib.sha256(src.read_bytes()).hexdigest()=="df205af3bb47f8f1a93c32858c5b22ef55f4807dbf35150979eff58098fa246a"
    rows=list(csv.DictReader(src.open(),delimiter="\t"));features=set()
    differences=[];lengths=[];cpgs=[];means=[];lower=[];upper=[];mwu_ratio=[]
    with (root/"S8-source-units.tsv").open("w") as out:
        for r in rows:
            chrom,start,end=r["chromosome"],int(r["start"]),int(r["stop"]);n=int(r["CpGs"])
            q,pw,pk=[Decimal(r[key]) for key in ("q","p_MWU","p_2D_KS")]
            effect,case,ctrl=[Decimal(r[key])/100 for key in ("difference_percentage_points","mean_percent_cases","mean_percent_controls")]
            assert 0<q<Decimal(".01") and 0<=pw<=1 and 0<pk<=1 and n>=10 and end>start and abs(effect)>Decimal(".1")
            assert 0<=case<=1 and 0<=ctrl<=1
            out.write("\t".join(map(str,(chrom,start,end,q,effect,n,pw,pk,case,ctrl)))+"\n")
            features.add((chrom,start,end));differences.append(float(effect*100));lengths.append(end-start);cpgs.append(n)
            means.append(float(100*abs(case-ctrl-effect)))
            qlo,qhi=interval(q);kslo,kshi=interval(pk);lower.append(qlo/kshi);upper.append(qhi/kslo)
            if pw:mwu_ratio.append(float(q/pw))
    assert len(rows)==len(features)==598
    return dict(status="PASS",selected_region_rows=len(rows),initial_significant_regions_reported=817,unreleased_difference=219,
            all_initial_rule_pass=len(rows),all_strict_rule_pass=len(rows),higher=sum(x>0 for x in differences),lower=sum(x<0 for x in differences),
            median_signed_difference_pp=statistics.median(differences),median_absolute_difference_pp=statistics.median(map(abs,differences)),
            median_cpgs=statistics.median(cpgs),reported_cpg_sum=sum(cpgs),median_stop_minus_start=statistics.median(lengths),
            maximum_group_means_minus_tabulated_effect_error_pp=max(means),printed_MWU_zeros=len(rows)-len(mwu_ratio),raw_q_over_nonzero_mwu_ratio_range=[min(mwu_ratio),max(mwu_ratio)],
            rounding_assumption="Each nonzero tabulated q and 2D-KS p rounded to two significant figures. A constant raw-p multiplier was tested at every row.",
            bonferroni_equivalent_integer_multiplier_interval=[math.ceil(max(lower)),math.floor(min(upper))],
            limitation="This compatibility does not identify the correction choice or the number of tests. Table S8 is selected; its 598 rows cannot recover all 817 significant regions, the 219 omitted coordinates, or the full discovery universe.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args()
    (a.root/"STUDY-P174.json").write_text(json.dumps(audit(a.root),indent=2)+"\n")
