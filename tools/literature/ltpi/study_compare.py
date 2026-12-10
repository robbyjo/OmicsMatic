"""Cross-check released discovery lead P values, signs and standardized effects against five GWAS pairs."""
import argparse,csv,hashlib,json,math,statistics
from collections import Counter,defaultdict
from pathlib import Path
from study_assets import SELECTED

# Total case/control columns in Supplementary Table 21 (full sets before its 30% sensitivity).
COUNTS={"Heart_disease":(38992,365984),"Diabetes":(18704,386272),"Breast_cancer":(19692,198183),
        "Prostate_cancer":(9195,177906),"Stroke":(11098,393878)}
# Table 2 counts grouped risk loci and gives an additional overlap count in parentheses.
LOCUS={"Heart_disease":(139,51),"Diabetes":(314,84),"Breast_cancer":(26,21),"Prostate_cancer":(27,36),"Stroke":(37,2)}


def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def allele_key(method,chrom,pos,a0,a1):
    if a0==a1:raise ValueError("Reflexive allele pair")
    return (method,str(chrom),int(pos),*sorted((a0,a1)))


def main(root,out):
    inputs=json.loads((root/"STUDY-ASSETS.json").read_bytes())
    fig=json.loads((root/"STUDY-FIGURE6.json").read_bytes())
    assert inputs["checked_all_headers"]==18 and fig["source_table_rows"]==619
    leads=rows(root/"figure6-leads.tsv")
    observed=defaultdict(list);paired={}
    for disease in SELECTED:
        pair=json.loads((root/(disease+"-paired.json")).read_bytes())
        paired[disease]=dict(**pair["totals"],chromosomes=len(pair["chromosomes"]),
            maximum_harmonized_A1FREQ_difference=max(r["max_harmonized_frequency_difference"] for r in pair["chromosomes"].values()),
            STable2_LTPI_independent_loci=LOCUS[disease][0],STable2_PheCode_independent_loci=LOCUS[disease][1])
        for r in rows(root/(disease+"-figure-positions.tsv")):
            k=allele_key(r["method"],r["chrom"],r["pos"],r["a0"],r["a1"])
            observed[k].append((disease,r))
    classified=[];ambiguous=0;missing=0;stroke_also_matched=0
    for lead in leads:
        k=allele_key(lead["method"],lead["chrom"],lead["pos"],lead["a0"],lead["a1"])
        candidates=observed[k]
        # The Figure 6 frame omits disease labels. Assign by the first independent numeric fingerprint
        # (unrounded-as-released SE) and test LOG10P and direction after assignment.
        hits=[(d,r) for d,r in candidates if float(r["se"])==float(lead["se"])]
        stroke_also_matched+=sum(d=="Stroke" for d,r in hits)
        hits=[x for x in hits if x[0]!="Stroke"]
        if len(hits)!=1:
            ambiguous+=int(len(hits)>1);missing+=int(not hits);continue
        d,r=hits[0]; orientation=1 if (r["a0"],r["a1"])==(lead["a0"],lead["a1"]) else -1
        z=orientation*float(r["beta"])/float(r["se"]);beta=float(lead["beta"])
        classified.append(dict(method=lead["method"],disease=d,variant=lead["variant"],set=lead["set"],orientation=orientation,
            logp_error=abs(float(lead["logp"])-float(r["logp"])),same_sign=z*beta>0,inferred_neff=(z/beta)**2,z=z,standardized_beta=beta))
    groups=defaultdict(list)
    for r in classified:groups[(r["disease"],r["method"])].append(r)
    calibration=[]
    for (d,m),rs in sorted(groups.items()):
        rs=sorted(rs,key=lambda x:(x["variant"],x["set"]))
        # One fixed lexical variant determines scale. Every other record is then out of calibration.
        anchor=rs[0];neff=anchor["inferred_neff"]
        checked=rs[1:]
        cases,controls=COUNTS[d];baseline=4*cases*controls/(cases+controls)
        calibration.append(dict(disease=d,method=m,assigned_rows=len(rs),held_out_standardization_rows=len(checked),
            lexical_anchor=anchor["variant"],anchor_inferred_N_eff=neff,STable21_full_case_control_N_eff=baseline,
            max_held_out_absolute_standardized_effect_difference=max(abs(r["z"]/math.sqrt(neff)-r["standardized_beta"]) for r in checked),
            max_published_log10p_difference=max(r["logp_error"] for r in rs),
            same_signed_effect=sum(r["same_sign"] for r in rs),swapped_alleles=sum(r["orientation"]==-1 for r in rs)))
    res=dict(status="MEASURED",DOI="10.1038/s41588-025-02370-4",paired_diseases=paired,
        total_variant_comparisons=sum(p["joined"] for p in paired.values()),figure_rows=len(leads),
        assigned_by_unique_alleles_and_exact_SE=len(classified),ambiguous_disease_rows=ambiguous,unassigned_disease_rows=missing,
        stroke_negative_control_exact_SE_matches=stroke_also_matched,
        figure_rows_with_identical_log10p=sum(r["logp_error"]==0 for r in classified),
        all_fig6_signs_matching=sum(r["same_sign"] for r in classified),calibration=calibration,
        held_out_standardized_effect_rows=sum(r["held_out_standardization_rows"] for r in calibration),
        note="The source figure lacks disease labels. Assignment uses chromosome, position, unordered explicit alleles and exact released SE. Discovery significance, signed effect direction and held-out standardized effect values were checked after assignment. No strand-complement guessing or pairwise row-order assumptions. Table 2 counts independent loci using unavailable UKB LD.",
        figure_uncertainty="The released notebook labels its OLS slope with the bootstrap SD of R-squared. Independent slope uncertainty and fixed-seed sensitivity appear in STUDY-FIGURE6.json.")
    res["status"]="PASS" if len(classified)==619 and res["figure_rows_with_identical_log10p"]==619 and res["all_fig6_signs_matching"]==619 and max(r["max_held_out_absolute_standardized_effect_difference"] for r in calibration)<1e-6 else "MEASURED_WITH_DISCREPANCIES"
    with out.open("x") as f:json.dump(res,f,indent=2,allow_nan=False);f.write("\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--stage",type=Path,required=True);cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args();main(a.stage,a.out)
