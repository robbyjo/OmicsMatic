"""Compare every ordered SME component and summary field with the original R and published numeric targets."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
from study_package import CASES,MODELS

FIELDS=("p","pve","vc","se")

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def rows(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def floating(s):
    return float("nan") if s in {"NA","NaN","nan"} else float(s)

def check(original,new,keys,fields,rtol=1e-6,atol=2e-8):
    if [[r[k] for k in keys] for r in original]!=[[r[k] for k in keys] for r in new]:
        raise ValueError("Variant/component coordinates or order differ")
    maximum={f:0. for f in fields};missing={f:0 for f in fields};failures=[]
    for x,y in zip(original,new):
        for f in fields:
            a,b=map(floating,(x[f],y[f]))
            if not math.isfinite(a) or not math.isfinite(b):
                if not (math.isnan(a) and math.isnan(b) or a==b):
                    failures.append(dict(key=[x[k] for k in keys],field=f,expected=x[f],observed=y[f]))
                else:missing[f]+=1
            else:
                delta=abs(a-b);maximum[f]=max(maximum[f],delta)
                if delta>atol+rtol*abs(a):
                    failures.append(dict(key=[x[k] for k in keys],field=f,expected=x[f],observed=y[f]))
    return dict(rows=len(original),fields=list(fields),cells=len(original)*len(fields),max_absolute=maximum,matched_nonfinite=missing,
                discrepancies=len(failures),first_discrepancies=failures[:3])

def compare(ref,obs):
    return {"summary":check(rows(ref/"results.tsv"),rows(obs/"results.tsv"),("id","index","chromosome","position"),FIELDS),
            "components":check(rows(ref/"components.tsv"),rows(obs/"components.tsv"),("id","component"),FIELDS)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("stage","packaged","vectors","out"):p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--direct001",default="ref001");p.add_argument("--direct003",default="ref003")
    p.add_argument("--baseline",type=Path,help="Earlier qualified package run, for exact numeric product comparison")
    a=p.parse_args();st=a.stage.resolve();dest=a.packaged.resolve()
    checks={};expectations={};assertions=rows(st/a.direct001/"source-tests.tsv")
    for tag in CASES:
        old=st/a.direct001/tag;modern=st/a.direct003/tag
        checks[tag]={m:compare((modern if m=="original003" else old),dest/m/tag) for m in MODELS}
        checks[tag]["direct_source_versions"]=compare(old,modern)
        if tag in CASES[:5]:
            target=rows(st/a.direct001/(tag+"-expected.tsv"))
            obs=rows(old/"components.tsv")
            result=check(target,obs,("id","component"),("vc","se"),atol=math.inf)
            individual=[]
            for reference,observed in zip(target,obs):
                for field in ("vc","se"):
                    diff=abs(floating(reference[field])-floating(observed[field]))
                    individual.append(dict(id=reference["id"],component=reference["component"],field=field,
                                           reference=reference[field],observed=observed[field],absolute_difference=diff))
            expectations[tag]={"target_loci":len(obs)//3,"source_expected_values":result["cells"],
                               "max_absolute":result["max_absolute"],"individual_cells_above_1e_6":sum(d["absolute_difference"]>1e-6 for d in individual),
                               "largest_individual_difference":max(individual,key=lambda d:d["absolute_difference"])}
    comparisons=[d for modes in checks.values() for model in modes.values() for d in model.values()]
    def summarize(tag):
        h=rows(st/a.direct001/tag/"results.tsv")
        return dict(loci=len(h),finite_p=sum(math.isfinite(floating(r["p"])) for r in h),negative_vc=sum(floating(r["vc"])<0 for r in h),
                    p_min=min((floating(r["p"]) for r in h if math.isfinite(floating(r["p"]))),default=None))
    m,n=[rows(st/a.direct001/tag/"results.tsv") for tag in ["all-masked","all-unmasked"]]
    if [r["id"] for r in m]!=[r["id"] for r in n]:raise ValueError("Full masked comparison has different IDs")
    differences=[abs(floating(x["p"])-floating(y["p"])) for x,y in zip(m,n)]
    ld=rows(st/a.direct001/"all-ld/results.tsv")
    if [r["id"] for r in ld]!=[r["id"] for r in n]:raise ValueError("LD mask did not return each focal SNP")
    ld_diff=[abs(floating(x["p"])-floating(y["p"])) for x,y in zip(ld,n)]
    panel_masks={}
    for tag in ("all-masked","all-ld"):
        refmask=rows(dest/"original001"/tag/"mask-counts.tsv")
        tested=rows(dest/"native"/tag/"diagnostics.tsv")
        if len(refmask)!=100 or len(tested)!=100:
            raise ValueError("Missing mask rows")
        for i,(orig,native) in enumerate(zip(refmask,tested)):
            if orig["index"]!=str(i+1) or native["id"]!=n[i]["id"] or orig["usable_partners"]!=native["active_partners"] or orig["source_divisor"]!=native["interaction_divisor"]:
                raise ValueError("Native partner counts or divisors differ from the original adapter")
        panel_masks[tag]=dict(active_partners_by_locus_count=dict(Counter(r["active_partners"] for r in tested)))
    total_failures=sum(d["discrepancies"] for d in comparisons)
    report=dict(status="PASS" if total_failures==0 else "DISCREPANCIES",jar_sha256=(dest/"jar.sha256").read_text().strip(),
                historical_sme="0.0.1",modern_smer="0.0.3",packaged_runs=len(CASES)*len(MODELS),direct_source_runs=len(CASES)*2,
                historical_source_test_cases=len(assertions),historical_source_assertions_passed=sum(int(r["passed"]) for r in assertions),
                archived_value_expectations=sum(e["source_expected_values"] for e in expectations.values()),
                tolerance_abs=2e-8,tolerance_rel=1e-6,all_summary_and_component_cells=sum(x["cells"] for x in comparisons),
                numeric_discrepancies=total_failures,mask_diagnostics=panel_masks,cases=checks,source_expectations=expectations,
                summaries={tag:summarize(tag) for tag in ("all-masked","all-unmasked","all-ld","mouse-unmasked")},
                synthetic_masked_vs_unmasked=dict(loci=len(differences),p_differs_above_1e_8=sum(x>1e-8 for x in differences),
                                                  max_absolute_p_difference=max(x for x in differences if math.isfinite(x))),
                synthetic_ld_mask_vs_unmasked=dict(loci=len(ld_diff),p_differs_above_1e_8=sum(x>1e-8 for x in ld_diff),max_absolute_p_difference=max(ld_diff)),
                measured_panel_source_sha256=sha(st/"mouse/STUDY-MOUSE-PANEL.json"),
                simulation_panel_source_sha256=sha(st/"fixture/STUDY-SIMULATION-PANEL.json"),
                trace_vector_sha256=dict(mouse=sha(st/"mouse-vectors.tsv"),simulation=sha(a.vectors)),
                scope="One-sided P, signed PVE, VC and SE for three components and the GxG summary. Source testthat tolerances apply separately to the 246 hard-coded VC/SE anchors.")
    if a.baseline:
        prior=a.baseline.resolve()
        same={}
        for model in MODELS:
            for tag in CASES:
                for product in ("results.tsv","components.tsv"):
                    relative=Path(model)/tag/product
                    if sha(prior/relative)!=sha(dest/relative):raise ValueError("A previous numeric product differs: "+str(relative))
                    same[str(relative)]=sha(dest/relative)
        report["baseline"]=dict(jar_sha256=(prior/"jar.sha256").read_text().strip(),all_numeric_tables_byte_identical=True,
                                numeric_tables=len(same),ordered_product_digest=hashlib.sha256(json.dumps(same,sort_keys=True).encode()).hexdigest())
    with a.out.open("x",encoding="utf8") as f:json.dump(report,f,indent=2,allow_nan=False);f.write("\n")
    if total_failures:raise SystemExit("Retained numerical discrepancies. See the case-wise results.")

if __name__=="__main__":
    main()
