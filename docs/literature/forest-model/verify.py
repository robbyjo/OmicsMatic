"""Compare forest-model with the original R tools, public numeric supplements and controlled models."""
import argparse
import csv
import hashlib
import random
import json
import math
import re
import subprocess
import sys
import tempfile

from pathlib import Path

try:
    import openpyxl
except ImportError:
    print("SKIP3. Install openpyxl for workbook verification.", file=sys.stderr)
    sys.exit(3)

HERE = Path(__file__).resolve().parent


def sources():
    return {'41588_2026_2697_MOESM4_ESM.xlsx': ['https://pmc-oa-opendata.s3.amazonaws.com/PMC13447103.1/41588_2026_2697_MOESM4_ESM.xlsx', '8bd52a3c4bedc317f154247c3d19931ad8c1e1f2bbae8f3f13ff023860e299d2'], '41588_2025_2419_MOESM2_ESM.xlsx': ['https://pmc-oa-opendata.s3.amazonaws.com/PMC12807868.1/41588_2025_2419_MOESM2_ESM.xlsx', 'e96cba6235e2afda8e2c27d86c48cec7cde768859dcc378dde29299ae056595a']}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def write(p, names, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(names.split())
        w.writerows(rows)


def read(p):
    with p.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def numerical(source,base):
    import openpyxl
    file, = source.glob("*2697*ESM.xlsx")
    w=openpyxl.load_workbook(file,read_only=True,data_only=True)
    sheet=w["ST2"]
    cols=[5,6,11,12,13]
    header=next(sheet.iter_rows(min_row=4,max_row=4,values_only=True))
    require([header[i] for i in [24]+cols]==["spear.seer","missing.per.olink","below.lod.per.olink","mean.l2.olink","sd.l2.olink","median.l2.olink"],"ST2 columns")
    values=[]
    absent=0
    for i,r in enumerate(sheet.iter_rows(min_row=5,values_only=True),5):
        if r[0] is None:
            require(not any(v is not None for v in r),"unidentified row")
            continue
        if r[24] is None:
            absent+=1
            continue
        require(all(type(r[j]) in (int,float) for j in [24]+cols),"unexpected data type")
        values.append(["row"+str(i),r[24],*[r[j] for j in cols]])
    w.close()
    require(len(values)==2460 and absent==2960,"P168 complete rows")
    write(base/"study.tsv","id response missing below mean sd median",values)
    file, = source.glob("*2419*ESM.xlsx")
    w=openpyxl.load_workbook(file,read_only=True,data_only=True)
    records=list(w["ST6_RF_Statistics"].values)
    w.close()
    require(records[0][1:]==("Samples","Match Group","Matches","Probability","FDR adjusted_p"),"ST6 schema")
    data=[["m"+str(i),r[1],r[3],r[4]] for i,r in enumerate(records[1:],2) if r[0] is not None]
    write(base/"matches.tsv","id trials matches probability",data)
    return [r[5] for r in records[1:] if r[0] is not None]


def start(args, base, mode, *opts, status=0):
    cmd=[args.java,"-jar",str(args.jar),"forest-model",mode,*opts,"--no-config","--no-log"]
    if mode=="fit" and "--rscript" not in opts:
        cmd+=["--rscript",args.rscript]
    p=subprocess.run(cmd,cwd=base,timeout=2000,capture_output=True,text=True)
    if status==0 and p.returncode==3:
        print(p.stderr[-750:],file=sys.stderr)
        raise SystemExit(3)
    require(p.returncode==status,(mode,status,p.returncode,p.stderr[-510:]))
    dest=base/opts[opts.index("--out")+1]
    if status:
        require({x.name for x in dest.iterdir()}=={"manifest.yaml","analysis-status.json","WARNINGS.md"}
                and ("SKIP3" if status==3 else "FAIL2") in p.stderr, "Failed analysis admitted results")


def fit_study(args,base):
    start(args,base,"fit","--task","regression","--engine","caret","--validation","ordered",
          "--folds","10","--mtry","2,3","--inner-folds","3","--inner-repeats","2",
          "--trees","500","--seed","42","--input","study.tsv","--out","study-fit")


def compare_rows(observed,reference,keys,numbers,tolerance=1e-10):
    require(len(observed)==len(reference)>0,("row count",len(observed),len(reference)))
    maximum=0.0
    for i,(a,b) in enumerate(zip(observed,reference)):
        for k,h in keys.items():
            require(a[k]==b[h],("wrong row",i,k,a[k],b[h]))
        for k,h in numbers.items():
            x,y=float(a[k]),float(b[h])
            scale=max(1e-300,abs(y)) if k in ("p","adjusted") else max(1.0,abs(y))
            error=abs(x-y)/scale
            require(math.isfinite(error) and error<tolerance,("numerical difference",i,k,x,y,error))
            maximum=max(error,maximum)
    return dict(rows=len(observed),compared=len(observed)*len(numbers),max_scaled_error=maximum)


def study_checks(fit,base,printed,checks):
    models=read(fit/"models.tsv")
    reference=read(base/"study-models.tsv")
    require(len(reference)==11 and len(printed)==30,"study sizes")
    checks["ordered models"]=compare_rows(models,reference,{"run":"run","seed":"seed"},{"mtry":"best"})
    scores=read(fit/"tuning.tsv")
    require(len(scores)==22 and all(r["metric"]=="RMSE" for r in scores),"inner grid")
    for m in ("2","3"):
        checks["tuning "+m]=compare_rows([r for r in scores if r["mtry"]==m],reference,{"run":"run"},{"score":"score"+m})
    predictions=read(fit/"predictions.tsv")
    require(len(predictions)==len(set(r["id"] for r in predictions))==2460,"outer rows")
    checks["ordered predictions"]=compare_rows(predictions,read(base/"study-predictions.tsv"),
                                                {"id":"id","run":"run"},{"prediction":"value"})
    table=read(base/"match-fit/matches.tsv")
    checks["upper tail and BH"]=compare_rows(table,read(base/"study-matches.tsv"),{},
                                              {"p":"p","adjusted":"adjusted"})
    exact=[]
    for x,r in zip(read(base/"matches.tsv"),table):
        require(r["id"]==x["id"],"summary row order")
        n,k,p=int(x["trials"]),int(x["matches"]),float(x["probability"])
        exact.append(math.comb(n,k)*p**k*(1-p)**(n-k))
    order=sorted(range(len(exact)),key=exact.__getitem__)
    low=1.0
    for i in reversed(range(len(order))):
        j=order[i]
        low=min(low,exact[j]*len(order)/(i+1))
        exact[j]=low
    differences=[]
    for i,(ref,r,point) in enumerate(zip(printed,table,exact),1):
        x=float(ref)
        tol=.5*10**(-len(str(ref).split(".")[1]))
        y=float(r["adjusted"])
        differences.append(dict(data_row=i,printed=ref,upper=y,upper_agrees=abs(x-y)<=tol,
                                exact_count=point,exact_agrees=abs(x-point)<=tol,decision_changed=(x<.05)!=(y<.05)))
    mse=sum((float(r["prediction"])-float(r["observed"]))**2 for r in predictions)/len(predictions)
    return dict(p168_complete=2460,p168_missing=2960,ordered_rmse=math.sqrt(mse),
                mtry_2=sum(r["mtry"]=="2" for r in models),p086=differences,
                upper_agree=sum(r["upper_agrees"] for r in differences),
                exact_agree=sum(r["exact_agrees"] for r in differences),
                changed=sum(r["decision_changed"] for r in differences))


def classification_checks(args,base,checks):
    rng=random.Random(713)
    for tag,n,p in [("balanced",60,675),("repeated",60,1005),("binary",90,6)]:
        labels=(["a"]*12+["b"]*19+["c"]*29) if tag=="balanced" else ["a","b"]*(n//2)
        variables=["f"+str(j+1) for j in range(p)]
        def row(i,level):
            return [i,level]+[rng.randint(-100,100)+(ord(level)-97)*15 for _ in variables]
        values=[row("i"+str(i+1),v) for i,v in enumerate(labels)]
        write(base/(tag+".tsv"),"id response "+" ".join(variables),values)
        flags=["--input",tag+".tsv","--task","classification","--out",tag,"--seed","42"]
        if tag=="balanced":
            variables.reverse()
            write(base/"external.tsv","id "+" ".join(variables),
                  [["e"+str(j+1)]+[rng.randint(-100,100) for _ in variables] for j in range(11)])
            flags+=["--engine","rf","--trees","1000","--balanced","true","--predict","external.tsv",
                    "--positive","b","--threshold","0.99"]
        elif tag=="repeated":
            flags+=["--engine","caret","--validation","holdout","--train-fraction","0.7",
                    "--repeats","30","--features","1000","--positive","b"]
        else:
            flags+=["--engine","caret","--validation","ordered","--folds","10","--mtry","2,3","--positive","b"]
        start(args,base,"fit",*flags)
    subprocess.run([args.rscript,"--vanilla",HERE/"classification.R"],check=True,cwd=base,timeout=1300)
    for tag,n,k,f in [("balanced",11,3,675),("repeated",540,2,1000),("binary",90,2,6)]:
        result=base/tag
        preds=read(result/"predictions.tsv")
        prob=read(result/"probabilities.tsv")
        imp=read(result/"importance.tsv")
        chosen=read(result/"models.tsv")
        require(len(preds)==n and len(prob)==n*k and len(imp)==len(chosen)*f,tag+" shape")
        if tag=="balanced":
            require(len(chosen)==1 and int(chosen[0]["per_class"])==12,"class-balanced bootstrap")
        if tag=="repeated":
            require(len(chosen)==31 and len({r["feature"] for r in imp})>1000,"predictor sampling")
            seen=set()
            for j in range(1,31):
                rows=[r for r in preds if int(r["run"])==j]
                require(len(rows)==18 and sum(r["observed"]=="b" for r in rows)==9,"stratified partition")
                seen.add(tuple(r["id"] for r in rows))
            require(len(seen)==30,"repeated holdout plans")
        if tag=="binary":
            require(len(chosen)==11 and len(set(r["id"] for r in preds))==90,"tenfold partition")
        ref=read(base/(tag+"-probs.tsv"))
        want=[]
        for r in ref:
            for name in "abc"[:k]:
                want.append({"run":r["run"],"id":r["id"],"class":name,"p":r[name]})
        checks[tag+" votes"]=compare_rows(prob,want,{"run":"run","id":"id","class":"class"},{"probability":"p"})
        for r,q in zip(preds,ref):
            require(r["prediction"]==max("abc"[:k],key=lambda c:float(q[c])),"predicted class")
            if tag=="balanced":
                require(r["above_threshold"]==str(float(q["b"])>.99).lower(),"strict cutoff")
        checks[tag+" importance"]=compare_rows(imp,read(base/(tag+"-imp.tsv")),
                                                {"run":"run","feature":"feature"},{"decrease":"decrease"})
        if tag!="balanced":
            metrics=[]
            for r in read(base/(tag+"-metrics.tsv")):
                for name in sorted(set(r)-{"run"}):
                    if r[name] not in ("NaN","NA"):
                        metrics.append(dict(run=r["run"],metric=name,value=r[name]))
            checks[tag+" metrics"]=compare_rows(read(result/"metrics.tsv"),metrics,
                                               {"run":"run","metric":"metric"},{"value":"value"})
    start(args,base,"fit","--task","classification","--input","binary.tsv","--validation","cv",
          "--rscript",str(base/"no-such-Rscript"),"--out","unavailable",status=3)
    start(args,base,"fit","--task","classification","--input","binary.tsv","--validation","cv",
          "--mtry","99","--out","invalid",status=2)
    return {"unavailable":3,"invalid":2}


def compare(args,base):
    checked={}
    for name,(url,h) in sources().items():
        require(digest(args.source/name)==h,"Restore original "+name+" from "+url)
        checked[name]=dict(url=url,sha256=h,bytes=(args.source/name).stat().st_size)
    jar=digest(args.jar)
    printed=numerical(args.source,base)
    checks={}
    subprocess.run([args.rscript,"--vanilla",HERE/"reference.R"],check=True,cwd=base,timeout=2400)
    fit_study(args,base)
    start(args,base,"matches","--input","matches.tsv","--out","match-fit")
    publication=study_checks(base/"study-fit",base,printed,checks)
    failure_tests=classification_checks(args,base,checks)
    require(jar==digest(args.jar),"JAR changed")
    for name,(_,h) in sources().items():
        require(digest(args.source/name)==h,"Study file changed")
    return dict(jar_sha256=jar,inputs=checked,versions=read(base/"study-fit/versions.tsv"),
                numeric_values=sum(r["compared"] for r in checks.values()),checks=checks,
                publication=publication,negative_tests=failure_tests)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("source","jar","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    args=parser.parse_args()
    args.jar=args.jar.resolve()
    args.source=args.source.resolve()
    with tempfile.TemporaryDirectory() as directory:
        report=compare(args,Path(directory))
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(report,stream,allow_nan=False,indent=2)
        stream.write("\n")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime.", exc, file=sys.stderr)
        sys.exit(3)
    except subprocess.CalledProcessError as exc:
        if exc.returncode == 3:
            sys.exit(3)
        print("FAIL2. Check reference or Java command output.", exc, file=sys.stderr)
        sys.exit(2)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print("FAIL2. Check inputs, runtime and output path.", exc, file=sys.stderr)
        sys.exit(2)
