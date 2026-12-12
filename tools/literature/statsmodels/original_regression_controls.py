"""Qualify grouped regression outputs against separate, direct statsmodels calls.

Run this script with each release's interpreter. Use --jar for the installed CLI,
or --worker to test the packaged Python resource before building the JAR.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import warnings

import numpy as np
import statsmodels
import statsmodels.api as sm


def write_observations(path, records):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def panel():
    rows = []
    for i in range(72):
        for m,shift in (("B",1),("A",0)):
            x = (i % 7 - 3) / 2
            z = (3*i % 11 - 5) / 2
            y = 2.3 + .3*x - .9*z + ((i*11+shift*5)%17 - 8)/9 + shift
            b = int(((i*7+shift*3)%19)/19 < .47+.08*x-.02*z)
            rows.append(dict(panel=m,y=y,x=x,z=z,duplicate=2*x,b=b,
                             freq=1+(i+shift)%6,cluster="participant-"+str(i//6),
                             count=(i*3+shift*2+i//6)%9))
    return rows


def direct(method, records, response, predictors, intercept, freq, family, correlation):
    y=np.array([float(r[response]) for r in records])
    x=np.array([([1.] if intercept else [])+[float(r[v]) for v in predictors] for r in records])
    with warnings.catch_warnings(record=True) as tracked:
        warnings.simplefilter("always")
        if method == "ols":
            model=sm.OLS(y,x)
        elif method == "binomial":
            weights=np.array([float(r["freq"]) for r in records]) if freq else None
            model=sm.GLM(y,x,family=sm.families.Binomial(),freq_weights=weights)
        elif method == "logit":
            model=sm.Logit(y,x)
        elif method == "gee":
            fam={"gaussian":sm.families.Gaussian,"binomial":sm.families.Binomial,"poisson":sm.families.Poisson}[family]()
            working={"independence":sm.cov_struct.Independence,"exchangeable":sm.cov_struct.Exchangeable}[correlation]()
            model=sm.GEE(y,x,groups=[r["cluster"] for r in records],family=fam,cov_struct=working)
        else:
            raise ValueError(method)
        fit=model.fit(disp=False) if method=="logit" else model.fit()
        fields=np.column_stack([fit.params,fit.bse,fit.tvalues,fit.pvalues,fit.conf_int()])
        rank=int(model.rank) if method=="ols" else int(np.linalg.matrix_rank(x))
        converged=None if method=="ols" else fit.mle_retvals["converged"] if method=="logit" else fit.converged
        summary=(fit.nobs,rank,fit.df_model,fit.df_resid,fit.scale,
                 fit.ssr if method=="ols" else None,fit.rsquared if method=="ols" else None,converged)
    return fields,summary,sorted(set(type(w.message).__name__ for w in tracked))


def launch(args, root, label, source, options, release=None, interpreter=None):
    dest=root/label
    release=release or statsmodels.__version__
    if args.jar:
        command=["java","-jar",str(args.jar),"statsmodels","fit","--input",str(source),"--out",str(dest),
                 "--reference-version",release,"--python",str(interpreter or sys.executable),"--no-config","--no-log",*options]
        result=subprocess.run(command,capture_output=True,text=True,timeout=90)
        warnings_file = dest/"WARNINGS.md"
    else:
        dest.mkdir()
        result=subprocess.run([sys.executable,"-B",str(args.worker),str(source),release,*options],
                              cwd=dest,capture_output=True,text=True,timeout=90)
        warnings_file=dest/("warnings.txt" if result.returncode==0 else "problem.txt")
    notice=warnings_file.read_text() if warnings_file.exists() else ""
    return dest,result.returncode,notice


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def numeric(actual, expected, label):
    obtained=float(actual)
    if math.isnan(expected):
        assert math.isnan(obtained),label
        return 0.
    if math.isinf(expected):
        assert obtained==expected,label
        return 0.
    assert math.isclose(obtained,expected,rel_tol=2e-12,abs_tol=2e-13),(label,obtained,expected)
    return abs(obtained-expected)


def compare(args):
    out=args.out.resolve()
    out.mkdir()
    data=panel()
    source=out/"models.tsv.gz"
    write_observations(source,data)
    cases=[
        ("ols-adjusted","ols","y",["x","z"],True,False,None,None),
        ("ols-no-intercept","ols","y",["x","z"],False,False,None,None),
        ("ols-constant","ols","y",[],True,False,None,None),
        ("ols-collinear","ols","y",["x","duplicate"],True,False,None,None),
        ("binomial-adjusted","binomial","b",["x","z"],True,False,None,None),
        ("binomial-frequencies","binomial","b",["x","z"],True,True,None,None),
        ("discrete-logit","logit","b",["x","z"],True,False,None,None),
    ]
    for family,response in (("gaussian","y"),("poisson","count"),("binomial","b")):
        for corr in ("independence","exchangeable"):
            cases.append(("gee-"+family+"-"+corr,"gee",response,["x","z"],True,False,family,corr))
    results={}
    parameter_checks=0
    summary_checks=0
    max_error=0.
    for name,method,response,predictors,intercept,freq,family,corr in cases:
        opts=["--method",method,"--response",response,"--by","panel","--intercept",str(intercept).lower()]
        if predictors:
            separator = ", " if args.jar and name == "ols-adjusted" else ","
            opts.extend(["--predictors", separator.join(predictors)])
        if freq:opts.extend(["--freq-weights","freq"])
        if family:opts.extend(["--group","cluster","--family",family,"--correlation",corr])
        dest,code,notice=launch(args,out,name,source,opts)
        assert code==0,(name,code,notice)
        estimates=rows(dest/"coefficients.tsv")
        summaries=rows(dest/"fit.tsv")
        assert [r["model"] for r in summaries]==["B","A"]
        terms=(["const"] if intercept else [])+predictors
        assert [r["model"] for r in estimates]==["B"]*len(terms)+["A"]*len(terms)
        for sample,summary in zip(("B","A"),summaries):
            fields,info,_=direct(method,[r for r in data if r["panel"]==sample],response,predictors,intercept,freq,family,corr)
            selected=[r for r in estimates if r["model"]==sample]
            assert [r["term"] for r in selected]==terms
            for row,values in zip(selected,fields):
                for term,expected in zip(("estimate","std_error","statistic","pvalue","ci_low","ci_high"),values):
                    max_error=max(max_error,numeric(row[term],expected,(name,sample,row["term"],term)))
                    parameter_checks+=1
            for k,v in zip(("nobs","rank","df_model","df_resid","scale","ssr","r_squared","converged"),info):
                if v is None: assert summary[k]=="",(name,k)
                elif k=="converged":assert summary[k]==str(bool(v)).lower(),(name,k)
                else:max_error=max(max_error,numeric(summary[k],v,(name,sample,k)))
                summary_checks+=1
        if name=="ols-collinear":assert "rank-deficient design" in notice,name
        assert json.loads((dest/"runtime.json").read_bytes())["statsmodels"]==statsmodels.__version__
        results[name]=dict(model_groups=2,terms=len(terms))
    # With Bernoulli outcomes, positive frequency weights repeat identical participant rows.
    subset=[r for r in data if r["panel"]=="A"]
    expanded=[r for r in subset for _ in range(r["freq"])]
    weighted,_,_=direct("binomial",subset,"b",["x","z"],True,True,None,None)
    repeated,_,_=direct("binomial",expanded,"b",["x","z"],True,False,None,None)
    assert np.allclose(weighted,repeated,rtol=1e-8,atol=5e-9)
    weighted_error=float(np.max(abs(weighted-repeated)))
    # Historical releases differ in whether saturated separation raises an exception or returns a warned fit.
    separated=[dict(y=0,x=t) for t in (-3,-2,-1)]+[dict(y=1,x=t) for t in (1,2,3)]
    sep=out/"separation.tsv";write_observations(sep,separated)
    try:
        values,_,sep_warnings=direct("binomial",separated,"y",["x"],True,False,None,None)
        expected_status=0
    except Exception as err:
        sep_warnings=[type(err).__name__]
        expected_status=2
    sepout,sepc,sepnote=launch(args,out,"separation",sep,["--method","binomial","--response","y","--predictors","x"])
    assert sepc==expected_status and any(w in sepnote for w in sep_warnings),(expected_status,sep_warnings,sepc,sepnote)
    if sepc==0:
        for row,v in zip(rows(sepout/"coefficients.tsv"),values):numeric(row["estimate"],v[0],"separation")
    if args.jar and sepc==2:assert not (sepout/"coefficients.tsv").exists()
    bad=out/"nonfinite.tsv";write_observations(bad,[dict(y=1,x="NaN"),dict(y=0,x=0)])
    failed,code,note=launch(args,out,"invalid",bad,["--method","ols","--response","y","--predictors","x"])
    assert code==2 and "nonfinite" in note and not (failed/"coefficients.tsv").exists()
    wrong="0.13.2" if statsmodels.__version__!="0.13.2" else "0.14.6"
    skipped,code,note=launch(args,out,"wrong-version",source,["--method","ols","--response","y","--predictors","x"],wrong)
    assert code==3 and statsmodels.__version__ in note and not (skipped/"coefficients.tsv").exists()
    if args.jar:
        skipped, code, note = launch(
            args, out, "missing-interpreter", source, ["--method", "ols", "--response", "y"],
            interpreter=out / "unavailable-python",
        )
        assert code == 3 and "--python" in note and not (skipped / "coefficients.tsv").exists()
        # A valid first fit followed by a constant, singular Logit model must publish no partial estimates.
        several = [dict(group="first", x=i % 5, y=int(i % 3 == 0)) for i in range(30)]
        several += [dict(group="last", x=1, y=i % 2) for i in range(8)]
        grouped = out / "grouped-failure.tsv"
        write_observations(grouped, several)
        failed, code, note = launch(
            args, out, "grouped-failure", grouped,
            ["--method", "logit", "--response", "y", "--predictors", "x", "--by", "group"],
        )
        assert code == 2 and "last" in note
        assert not any((failed / f).exists() for f in ("coefficients.tsv", "fit.tsv", "runtime.json"))
    return dict(status="PASS",statsmodels=statsmodels.__version__,python=sys.version.split()[0],
                jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest() if args.jar else None,
                independent_method_cases=len(cases),fits_checked=2*len(cases),coefficient_fields_checked=parameter_checks,
                summary_fields_checked=summary_checks,maximum_absolute_error=max_error,methods=results,
                expanded_frequency_rows=len(expanded),frequency_replication_maximum_absolute_error=weighted_error,
                separation_exit=sepc,separation_warning_or_error=sep_warnings,
                invalid_input_exited_2=True,mismatched_release_exited_3=True,
                spaced_predictor_list_checked=bool(args.jar), missing_interpreter_exited_3=True if args.jar else None,
                grouped_failure_discarded_partial_results=True if args.jar else None)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    runner=parser.add_mutually_exclusive_group(required=True)
    runner.add_argument("--jar",type=lambda s:Path(s).resolve());runner.add_argument("--worker",type=lambda s:Path(s).resolve())
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    receipt=compare(args)
    (args.out/"comparison.json").write_text(json.dumps(receipt,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v for k,v in receipt.items() if k!="methods"}))
