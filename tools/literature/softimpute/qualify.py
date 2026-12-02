"""Check packaged SoftImpute against direct CRAN and the archived depression-study wrapper."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import statistics

DATA_SHA = "477b123b00f58be96ad835529bfadabc7152a49f9b214bb79fde487f4f2b09f9"
WRAPPER_SHA = "958f8728841d886581c7852e48a526b4323e3f39058605f31e0155049a04c775"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:return list(csv.reader(f))


def put(path, records):
    with path.open("w",encoding="utf8",newline="") as f:csv.writer(f).writerows(records)


def compare(left,right,rtol=1e-10,atol=2e-10):
    assert len(left)==len(right),(len(left),len(right))
    errors=[]
    for a,b in zip(left,right):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            x,y=float(x),float(y)
            assert math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,rel_tol=rtol,abs_tol=atol),(x,y)
            errors.append(abs(x-y))
    return max(errors,default=0)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","rscript","library","data","wrapper","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    args=parser.parse_args()
    a={k:p.resolve() for k,p in vars(args).items()}
    out=a["out"];out.mkdir()
    assert digest(a["data"])==DATA_SHA and digest(a["wrapper"])==WRAPPER_SHA
    ref_script=Path(__file__).with_name("reference_fit.R").resolve()
    matrix=out/"panel.csv"
    with a["data"].open(newline="") as f:
        reader=csv.DictReader(f)
        traits=["age","sex","neuroticismscore.baseline","LifetimeMDD","GPpsy","SelfRepDep","ICD10Dep"]
        data=[["ID",*traits]]
        for index,rec in enumerate(reader):
            if index==160:break
            key="00,001" if index==0 else ("NA" if index==1 else "%06d"%index)
            data.append([key,*[rec[t] for t in traits]])
        put(matrix,data)
    cli=[a["java"],"-jar",a["jar"],"softimpute"]
    flags=["--rscript",a["rscript"],"--library",a["library"]]
    def run(cmd,wd,log,code=0):
        with log.open("w",encoding="utf8") as f:
            r=subprocess.run(list(map(str,cmd)),cwd=wd,stdout=f,stderr=subprocess.STDOUT)
        assert r.returncode==code,(log,r.returncode,code)
    report={}
    def trial(name,profile,opts,directmode,native=False,source=matrix,direct_args=()):
        dest=out/name
        run([*cli,"--profile",profile,"--input",source,"--id-column","ID","--out",dest,*opts,*([] if native else flags)],out,out/(name+".log"))
        res=dest/"results"
        direct=out/("reference-"+name);direct.mkdir()
        run([a["rscript"],"--vanilla",ref_script,a["library"],source,directmode,a["wrapper"],*direct_args],direct,direct/"run.log")
        table=rows(res/"completed.csv");expected=rows(direct/"completed.csv")
        assert table[0][1:]==expected[0][1:]==rows(source)[0][1:]
        assert [r[0] for r in table[1:]]==[r[0] for r in expected[1:]]==[r[0] for r in rows(source)[1:]]
        max_error=compare([r[1:] for r in table[1:]],[r[1:] for r in expected[1:]],2e-8,3e-8)
        vals=[float(r[1]) for r in rows(res/"singular-values.csv")[1:]]
        compare([[v] for v in vals],rows(direct/"d.csv")[1:],2e-8,3e-8)
        u=[r[1:] for r in rows(res/"participants.csv")[1:]]
        v=[r[1:] for r in rows(res/"traits.csv")[1:]]
        u0=rows(direct/"u.csv")[1:];v0=rows(direct/"v.csv")[1:]
        d0=[float(r[0]) for r in rows(direct/"d.csv")[1:]]
        def factor_matrix(us,vs,ds):
            return [[sum(float(a)*d*float(b) for a,d,b in zip(row,ds,col)) for col in vs] for row in us]
        delta=compare(factor_matrix(u,v,vals),factor_matrix(u0,v0,d0),2e-8,3e-8)
        fit=dict(zip(*rows(res/"fit.csv")))
        lam=float((direct/"lambda.txt").read_text())
        assert math.isclose(float(fit["lambda"]),lam,rel_tol=1e-12,abs_tol=1e-12)
        item=dict(cells=(len(table)-1)*(len(table[0])-1),selected_lambda=lam,filled=int(fit["filled"]),rank=int(fit["positive_rank"]),
                  max_absolute_completed_error=max_error,max_absolute_factor_product_error=delta)
        if (res/"cv.csv").exists():
            curve=rows(res/"cv.csv")[1:]
            item.update(penalties=len(curve),max_absolute_loss_curve_error=compare(curve,rows(direct/"cv.csv")[1:]))
        if (res/"heldout.csv").exists():
            observed=rows(res/"heldout.csv")[1:];truth=rows(direct/"heldout.csv")[1:]
            assert [r[:2] for r in observed]==[r[:2] for r in truth]
            compare([r[2:] for r in observed],[r[2:] for r in truth]);item["outer_hidden"]=len(truth)
            for trait,count,mse,r2 in rows(res/"heldout-metrics.csv")[1:]:
                pairs=[(float(r[2]),float(r[3])) for r in truth if r[1]==trait]
                assert len(pairs)==int(count)
                if not pairs:
                    assert mse==r2==""
                    continue
                mean=sum((x-y)**2 for x,y in pairs)/len(pairs)
                compare([[mse]],[[mean]])
                xs,ys=zip(*pairs)
                if len(set(xs))>1 and len(set(ys))>1:
                    compare([[r2]],[[statistics.correlation(xs,ys)**2]])
                else:assert r2==""
        if (res/"fold-loss.csv").exists():
            fold=rows(res/"folds.csv")[1:]
            original={ (r[0],t) for r in rows(source)[1:] for t,value in zip(rows(source)[0][1:],r[1:]) if value!="" }
            assert len(fold)==len(original) and {(r[0],r[1]) for r in fold}==original
            assert fold==rows(direct/"folds.csv")[1:]
            compare(rows(res/"fold-loss.csv")[1:],rows(direct/"fold-loss.csv")[1:])
            item["folds"]=len({r[2] for r in fold});item["heldout_observations"]=len(original)
            if (res/"fold-scale.csv").is_file():
                scales=rows(res/"fold-scale.csv")[1:]
                for j in range(1,item["folds"]+1):
                    observed=[r[1:] for r in scales if r[0]==str(j)]
                    expected_scale=rows(direct/("scale-%d.csv"%j))[1:]
                    assert [r[0] for r in observed]==[r[0] for r in expected_scale]
                    compare([r[1:] for r in observed],[r[1:] for r in expected_scale])
                item["fold_specific_scales_compared"]=len(scales)
        report[name]=item
    for name in ("mdd","copy","random"):
        opts=[] if name=="mdd" else ["--mask-mode",name,"--mask-fraction","0.05","--lambda-count","8"]
        trial(name,"mdd",opts,name)
    for f in (5,10):
        trial("cv%d"%f,"cv",["--folds",str(f),"--lambdas","0.5,2,8,108","--rank","3"],"cv%d"%f)
    trial("cv5scaled","cv",["--folds","5","--lambdas","0.5,2,8,108","--rank","3","--standardize","true"],"cv5scaled")
    for name,solver,lam,k,it,tol,stand in [
            ("als-fixed","als",108,3,100,1e-5,False),("svd-plain","svd",2,3,100,1e-5,False),
            ("svd-scaled","svd",0.3,4,350,1e-8,True),("svd-zero","svd",1e6,3,100,1e-5,False),
            ("svd-capped","svd",1,35,2,1e-12,True)]:
        native=solver=="svd"
        trial(name,"svd-java" if native else "fixed",
              ["--lambdas",str(lam),"--rank",str(k),"--max-iterations",str(it),"--tolerance",str(tol),"--standardize",str(stand).lower()],
              solver,native,direct_args=(str(stand).lower(),str(lam),str(k),str(it),str(tol)))
    assert "iteration limit" in (out/"svd-capped/WARNINGS.md").read_text()
    assert "Rank was reduced" in (out/"svd-capped/WARNINGS.md").read_text()
    large=out/"large-panel.csv"
    with a["data"].open(newline="") as f:
        from itertools import islice
        put(large,islice(csv.reader(f),5001))
    trial("larger-panel-svd","svd-java",["--lambdas","5","--rank","4","--max-iterations","200",
          "--tolerance","1e-6","--standardize","true"],"svd",True,large,("true","5","4","200","1e-6"))
    negative={}
    def neg(name,source,profile,code,*opts):
        dest=out/name
        run([*cli,"--input",source,"--id-column","ID","--profile",profile,"--out",dest,*opts],out,out/(name+".log"),code)
        status=json.loads((dest/"analysis-status.json").read_bytes())
        assert status["exit"]==code and (dest/"WARNINGS.md").stat().st_size>40 and not (dest/"results").exists()
        negative[name]=status["status"]
    neg("no-r",matrix,"fixed",3,"--rscript",out/"absent-Rscript.exe","--lambdas","1")
    neg("no-library",matrix,"mdd",3,"--rscript",a["rscript"],"--library",out/"absent-library")
    neg("bad-profile-option",matrix,"mdd",2,"--lambdas","1")
    neg("duplicate-lambda",matrix,"cv",2,"--lambdas","1,1")
    neg("invalid-scale",matrix,"mdd",2,"--standardize","false")
    for name,cells in {"nonfinite":[["x","NaN","2"],["y","3","8"]],"repeat-id":[["x","1",""],["x","2","3"]],
                       "constant":[["x","1","2"],["y","1","3"]]}.items():
        f=out/(name+".csv");put(f,[["ID","a","b"],*cells])
        for profile in ("svd-java","fixed"):
            neg(name+"-"+profile,f,profile,2,"--standardize","true","--lambdas","1",*(flags if profile=="fixed" else []))
    q=dict(packaged_jar_sha256=digest(a["jar"]),wrapper_sha256=WRAPPER_SHA,reference_sha256=DATA_SHA,
           public_simulated_participants=160,traits=traits,comparisons=report,negative_controls=negative,
           r_runtime=(out/"mdd/results/runtime.txt").read_text().splitlines())
    (out/"QUALIFICATION.json").write_text(json.dumps(q,indent=2,allow_nan=False)+"\n")
    print(json.dumps({k:v.get("max_absolute_completed_error") for k,v in report.items()}))


if __name__=="__main__":main()
