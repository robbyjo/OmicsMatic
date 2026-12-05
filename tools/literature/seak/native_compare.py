"""Compare the production SEAK native CLI and all null eigenvalues to the independent original API controls."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

def digest(path):
    mark=hashlib.sha256()
    with path.open("rb") as source:
        for part in iter(lambda:source.read(8*1024*1024),b""):
            mark.update(part)
    return mark.hexdigest()

def matching(value, target, limit):
    if not math.isfinite(value) or not math.isfinite(target):
        raise ValueError("Unexpected nonfinite control value")
    delta=abs(value-target)
    if delta>limit*max(abs(target),1):
        raise ValueError(f"Original/native numerical disagreement: {value}, {target}")
    return delta

def edge_controls(jar, work):
    """The original can report a missing saddle estimate or invoke an extreme-tail fallback."""
    import numpy as np
    from seak.scoretest import ScoretestNoK

    validated={}
    for name,n,requested,expected_exit in (("mean_saddle_undefined",8,"saddle",2),("extreme_davies_fallback",128,"davies",0)):
        base=work/name
        base.mkdir()
        i=np.arange(n)
        g=np.column_stack((np.where(i%2==0,1.,-1.),np.where((i//2)%2==0,1.,-1.)))
        y=(i==0).astype(float) if n==8 else g[:,0]
        model=ScoretestNoK(y,None)
        p=float(model.pv_alt_model(g,method=requested))
        q=float(model._score(g)[0])
        (base/"samples.tsv").write_text("sample_id\tphenotype\n"+"".join(f"s{k}\t{v}\n" for k,v in enumerate(y)))
        (base/"scores.tsv").write_text("sample_id\ta\tb\n"+"".join(f"s{k}\t{a}\t{b}\n" for k,(a,b) in enumerate(g)))
        (base/"sets.tsv").write_text("set_id\tfeature_id\nh\ta\nh\tb\n")
        run=base/"native"
        process=subprocess.run(["java","-jar",jar,"seak","test-native","--trait","quantitative","--samples",str(base/"samples.tsv"),
            "--scores",str(base/"scores.tsv"),"--sets",str(base/"sets.tsv"),"--method",requested,"--out",str(run)],capture_output=True,text=True)
        if process.returncode!=expected_exit:raise ValueError("Unexpected edge-control exit: "+name)
        with (run/"results/tests.tsv").open() as file:
            row,=list(csv.DictReader(file,delimiter="\t"))
        if abs(float(row["statistic"])-q)>1e-9:raise ValueError("Edge statistic differs")
        if n==8:
            if not(math.isnan(p) and math.isnan(float(row["p_value"])) and row["status"]=="unreportable" and row["method"]=="saddle"):
                raise ValueError("Lost source saddle NaN")
        elif not(math.isclose(p,float(row["p_value"]),rel_tol=5e-11,abs_tol=0)
                and row["method"]=="davies-to-saddle" and row["status"]=="reported"):
            raise ValueError("Lost extreme-tail fallback or precision")
        if not (run/"WARNINGS.md").is_file():raise ValueError("Missing warnings for source edge case")
        validated[name]={"expected_exit":expected_exit,"source_status":row["status"],"source_pvalue":p if math.isfinite(p) else "NaN",
                         "native_method":row["method"],"matched_original":True,"warning_file_present":True}
    return validated

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("jar","fixtures","oracle","work","probe","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    args=p.parse_args()
    args.work.mkdir(parents=True,exist_ok=False)
    oracle=json.loads(args.oracle.read_bytes())
    jar=str(args.jar.resolve())
    subprocess.run(["javac","-encoding","UTF-8","-cp",jar,"-d",str(args.work),str(args.probe)],check=True)
    spectra={}
    for trait in ("binary","quantitative"):
        probe=subprocess.run(["java","-cp",str(args.work)+":"+jar,"org.jlinalg.cli.SeakSpectrumProbe",str(args.fixtures/trait),trait],
                             check=True,capture_output=True,text=True)
        for line in probe.stdout.splitlines():
            config,name,numbers=line.split("\t")
            spectra[config,name]=json.loads(numbers)
    result={}
    for config,sets in oracle.items():
        trait,null,mode,kernel=config.split(".")
        if null!="fixed": continue
        d=args.fixtures/trait
        group={"sets":len(sets),"runs":{},"eigenvalues":0,"max_eigenvalue_absolute_difference":0.0}
        for name,truth in sets.items():
            measured=spectra[config,name]
            if len(measured)!=len(truth["eigenvalues"]): raise ValueError("Eigenvalue count mismatch")
            for real,expected in zip(measured,truth["eigenvalues"]):
                delta=matching(real,expected,2e-10)
                group["eigenvalues"]+=1
                group["max_eigenvalue_absolute_difference"]=max(group["max_eigenvalue_absolute_difference"],delta)
        for method in ("auto","davies","saddle"):
            run=args.work/(config+"."+method)
            cmd=["java","-jar",jar,"seak","test-native","--samples",str(d/"samples.tsv"),"--scores",str(d/"scores.tsv"),
                 "--sets",str(d/"sets.tsv"),"--trait",trait,"--covariates","cov1,cov2","--kernel",kernel,"--method",method,"--out",str(run)]
            if mode!="none":cmd+=["--condition",str(d/"condition.tsv"),"--condition-sets",str(d/"condition-sets.tsv"),"--condition-mode",mode]
            subprocess.run(cmd,check=True,capture_output=True,text=True)
            with (run/"results/tests.tsv").open() as f:
                rows=list(csv.DictReader(f,delimiter="\t"))
            if [r["set_id"] for r in rows]!=list(sets):raise ValueError("Missing or reordered association tests")
            metrics={"reported":0,"score_fields":0,"probabilities":0,"coefficients_and_variances":0,
                     "max_absolute_difference":{k:0.0 for k in ("statistic","p_value","beta","variance")}}
            for row in rows:
                truth=sets[row["set_id"]]
                if row["status"]!="reported" or int(row["n_samples"])!=50:raise ValueError("Unreportable author test")
                metrics["reported"]+=1
                for label, key, tally in (("statistic","statistic","score_fields"),("p_value",method,"probabilities"),
                                         ("beta","beta","coefficients_and_variances"),("variance","variance","coefficients_and_variances")):
                    if key in truth:
                        delta=matching(float(row[label]),truth[key],2e-10)
                        metrics["max_absolute_difference"][label]=max(metrics["max_absolute_difference"][label],delta)
                        metrics[tally]+=1
                    elif row[label]!="NA":raise ValueError("Unexpected coefficient for unsupported test")
            group["runs"][method]=metrics
        result[config]=group
    obs={"status":"passed","jar_sha256":digest(args.jar),"source_commit":"2d49c3977b22ed26587c864967726ab3bb6ba70e",
         "scoretest_py_sha256":"a6f3bb370c530b220b562d0e65f384c1122bdf56bdcdc5537d81d45f93ed00b7",
         "original_davies_cpp_sha256":"276637108fdf13ea06129b0aa779f387ca84d5c7a25d1b2fac083d2f6dae05a1",
         "control":"Both 50-sample full-rank PLINK fixtures distributed with SEAK 0.4.3. Signed weighted features; reversed score table order.",
         "scope":"Two fixed-effect traits, linear kernels and burden, covariate adjustment, and quantitative G2. "
                 "The six original kinship-model cases are outside the native scope.",
         "comparison_tolerance":"2e-10 * max(1,abs(original))", "cases":result, "constructed_edge_controls":edge_controls(jar,args.work)}
    args.out.write_text(json.dumps(obs,indent=2)+"\n")

if __name__=="__main__":
    main()
