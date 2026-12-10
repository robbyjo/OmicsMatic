"""Compare per-gene duplication tables and fits to the two actual upstream R releases."""
import argparse
import csv
import json
import math
from pathlib import Path
import struct
from study_inputs import sha
from study_runs import CASES,case_id

def rows(path):
    with path.open() as src:return list(csv.DictReader(src,delimiter="\t"))
def number(x):
    return math.nan if x in ("NA","NaN","nan","") else float(x)
def relative(x,y):
    return abs(x-y)/max(1,abs(x),abs(y))
def same_rates(reference,got):
    assert len(reference)==len(got) and reference[0].keys()==got[0].keys()
    err=0;missing=0;finite=0
    for a,b in zip(reference,got):
        assert a["ID"]==b["ID"]
        for key in a.keys()-{"ID"}:
            x,y=number(a[key]),number(b[key])
            if math.isnan(x):assert math.isnan(y);missing+=1
            else:
                assert math.isfinite(y)
                e=relative(x,y);err=max(err,e);finite+=1
                assert e<1e-12,(key,x,y,e)
                if key in ("geneLength","allCountsMulti","filteredCountsMulti","dupsPerIdMulti","allCounts","filteredCounts","dupsPerId"):assert x==y
    return dict(genes=len(reference),finite_numeric_cells=finite,matching_missing_numeric_cells=missing,max_scaled_error=err)

def check(stage,jar,products):
    result={}
    for version in ("1.36.0","1.44.0"):
        bycase={}
        for case in CASES:
            name=case_id(case);unmarked=case[1]=="original-inputs";direct=stage/"direct"/version/name
            orig=products/"original-package"/version/name;native=products/"native-package"/version/name
            orig_counts=orig.with_name(name+"-counts") if unmarked else orig
            truth=rows(direct/"rates.tsv")
            orig_ok=same_rates(truth,rows(orig_counts/"rates.tsv"))
            native_ok=same_rates(truth,rows(native/"rates.tsv"))
            denom=rows(direct/"denominators.tsv")[0];fit=rows(direct/"fit.tsv")[0]
            ng=rows(native.with_name(name+"-fit")/"fit.tsv")[0]
            assert (fit["converged"].lower()==ng["converged"].lower() and
                    all(int(fit[k])==int(ng[t]) for k,t in [("rank","rank"),("iterations","iterations"),("observations","genes_used")]))
            numeric=("log_intercept","log_slope","intercept","slope","deviance")
            native_model_error=max(relative(number(ng[k]),number(fit[k])) for k in numeric)
            assert native_model_error<1e-8
            nf=rows(native.with_name(name+"-fit")/"fitted.tsv")
            df=rows(direct/"fitted.tsv");assert len(df)==len(nf)==int(fit["observations"])
            fitted_error=0
            for a,b in zip(df,nf):
                assert a["ID"]==b["ID"]
                fitted_error=max(fitted_error,abs(float(a["fitted_probability"])-float(b["fitted"])))
            assert fitted_error<1e-10
            if unmarked:
                assert fit["converged"]=="FALSE" and "nonconverged" in (orig/"WARNINGS.md").read_text()
                assert not any((orig/f).exists() for f in ["rates.tsv","fit.tsv","density.png"])
                assert "did not converge" in (native.with_name(name+"-fit")/"WARNINGS.md").read_text()
                original_model=dict(status="FAIL2_NONCONVERGED",counts_only_recovery="PASS")
            else:
                actual=rows(orig/"fit.tsv");assert [x["term"] for x in actual]==["(Intercept)","x"]
                e=max(relative(float(fit[k]),float(actual[i][q])) for k,i,q in [
                    ("log_intercept",0,"coefficient"),("log_slope",1,"coefficient"),("intercept",0,"exponentiated"),
                    ("slope",1,"exponentiated"),("deviance",0,"deviance")])
                assert e<1e-12 and all(int(x["iterations"])==int(fit["iterations"]) and x["converged"]==fit["converged"] for x in actual)
                with (orig/"density.png").open("rb") as image:header=image.read(24)
                assert header.startswith(b"\x89PNG\r\n\x1a\n") and struct.unpack(">II",header[16:24])==(1000,800)
                original_model=dict(status="PASS",max_scaled_error=e,original_density_plot_dimensions=[1000,800])
            assigned=sum(int(x["allCounts"]) for x in truth);dups=sum(int(x["dupsPerId"]) for x in truth)
            multi_assigned=sum(int(x["allCountsMulti"]) for x in truth);multi_dups=sum(int(x["dupsPerIdMulti"]) for x in truth)
            bycase[name]=dict(original_rates=orig_ok,native_rates=native_ok,original_fit=original_model,
                native_fit=dict(genes=int(fit["observations"]),max_error_scaled=native_model_error,
                                maximum_fitted_probability_abs_error=fitted_error,iterations=int(fit["iterations"]),converged=fit["converged"]=="TRUE"),
                direct_summary=dict(mapped_multi=int(denom["mapped_multi"]),mapped_unique=int(denom["mapped_unique"]),
                    assigned_unique=assigned,duplicates_assigned_unique=dups,assigned_multi_included=multi_assigned,
                    duplicates_assigned_multi_included=multi_dups,intercept_odds=float(fit["intercept"]),slope_odds_multiplier_per_tenfold_RPK=float(fit["slope"]),
                    direct_fit_probabilities_at_RPK_1_and_100=[1/(1+math.exp(-float(fit["log_intercept"])-x*float(fit["log_slope"]))) for x in (0,2)] if not unmarked else None))
        result[version]=bycase
    release_compare={}
    for case in CASES:
        name=case_id(case)
        a,b=[rows(stage/"direct"/v/name/"rates.tsv") for v in ("1.36.0","1.44.0")]
        release_compare[name]=same_rates(a,b)
    return dict(status="PASS",jar_sha256=sha(jar),scope="Independent human HeLa control-lane chr14 RNA-seq QC; no osteoarthritis individual data.",
                original_versions=["dupRadar 1.36.0 with Rsubread 2.20.0","dupRadar 1.44.0 with Rsubread 2.28.0"],
                original_R="4.6.2",cases_per_release=len(CASES),unique_public_lanes=4,per_release=result,
                release_to_release_direct_rates=release_compare,
                tolerances=dict(rate_scaled=1e-12,original_fit_scaled=1e-12,native_fit_scaled=1e-8,fitted_probability_absolute=1e-10))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--jar",required=True,type=Path);p.add_argument("--packages",type=Path);p.add_argument("--report",type=Path);a=p.parse_args()
    (a.report or a.stage/"STUDY-COMPARISON.json").write_text(json.dumps(check(a.stage,a.jar,a.packages or a.stage),indent=2)+"\n")
