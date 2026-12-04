"""Compare original PRS-CSx with the Java adapter and independently recompute allele scores and selection.

Run with the installed PRS-CSx Python and numpy. Supply --home, --jar, --work (new output),
--data (restored example files) and --panels (1kg/ and ukbb/ subdirectories).
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess as sp
import numpy as np


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter="\t"))


def write(path,rows):
    with path.open("w",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)


def java(a,*args,expected=0):
    result=sp.run(["java","-Xmx2g","-jar",str(a.jar),*map(str,args)],capture_output=True,text=True)
    if result.returncode!=expected:
        raise RuntimeError(str(args)+"\n"+result.stdout+result.stderr)
    return result


def prepare(a):
    for pop in ("EUR","AFR","EAS"):
        rows=[["SNP","A1","A2","BETA","SE"]]
        with gzip.open(a.data/(pop+".chr22.glm.linear.gz"),"rt") as f:
            header=f.readline().split()
            for line in f:
                r=dict(zip(header,line.split(),strict=True))
                assert r["TEST"]=="ADD" and r["ERRCODE"]=="." and r["A1"] in (r["REF"],r["ALT"])
                assert int(r["OBS_CT"])==(80000 if pop=="EUR" else 20000)
                other=r["REF"] if r["A1"]==r["ALT"] else r["ALT"]
                rows.append([r["ID"],r["A1"],other,r["BETA"],r["SE"]])
        write(a.work/(pop+".tsv"),rows)


def case(a,name,profile,panel,pops,mode,short=False,demo=False):
    src=a.data/"upstream" if demo else a.work
    stats=[src/(p+"_sumstats.txt" if demo else p+".tsv") for p in pops]
    ns=[200000 if demo else 80000 if p=="EUR" else 20000 for p in pops]
    bim=a.data/("upstream/test.bim" if demo else "chr22.bim")
    manifest=a.work/(name+".tsv")
    write(manifest,[["pop","n_gwas","sumstats"],*zip(pops,ns,stats)])
    result=a.work/name
    args=["fit","--home",a.home,"--profile",profile,"--ref",a.panels/panel,"--manifest",manifest,
          "--bim",bim,"--chrom","22","--seed","73","--phi",mode,"--out",result]
    if short:
        args+=["--iterations","60","--burnin","30"]
    java(a,"prscsx",*args)
    values=("1e-6","1e-4","1e-2","1") if mode=="study-grid" else (mode,)
    record={}
    for i,phi in enumerate(values):
        label="auto" if phi=="auto" else {1e-6:"phi-1.0E-6",1e-4:"phi-1.0E-4",.01:"phi-0.01",1.:"phi-1.0"}[float(phi)]
        direct=a.work/("original-"+name+str(i))
        direct.mkdir()
        command=[str(a.home/"env/bin/python"),"-B",str(a.home/profile/"PRScsx.py"),"--ref_dir="+str(a.panels/panel),
                 "--bim_prefix="+str(bim.with_suffix("")),"--sst_file="+",".join(map(str,stats)),"--n_gwas="+",".join(map(str,ns)),
                 "--pop="+",".join(pops),"--chrom=22","--seed=73","--out_dir="+str(direct),"--out_name=result"]
        if phi!="auto":
            command+=["--phi="+phi]
        if short:
            command+=["--n_iter=60","--n_burnin=30"]
        with (direct/"original.log").open("w") as f:
            sp.run(command,check=True,stdout=f,stderr=sp.STDOUT,
                   env={**os.environ,**{k:"1" for k in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS","NUMEXPR_NUM_THREADS")}})
        record[label]={}
        for p in pops:
            original,=direct.glob("result_"+p+"*.txt")
            assert original.read_bytes()==(result/"work"/label/original.name).read_bytes()
            rows=[line.split() for line in original.read_text().splitlines()]
            weights=tsv(result/"weights"/(label+"-"+p+".tsv"))
            assert [[w["variant"],w["ea"],w["oa"],w["weight"]] for w in weights]==[[r[1],r[3],r[4],r[5]] for r in rows]
            record[label][p]=dict(variants=len(rows),posterior_sha256=sha(original))
    return name,record


def downstream(a):
    bim=[line.split() for line in (a.data/"chr22.bim").read_text().splitlines()]
    fam=[line.split() for line in (a.data/"chr22.fam").read_text().splitlines()]
    target={r[1]:(i,r[4],r[5]) for i,r in enumerate(bim)}
    raw=np.fromfile(a.data/"chr22.bed",dtype=np.uint8)
    assert list(raw[:3])==[108,27,1]
    payload=raw[3:].reshape(len(bim),-1)
    codes=np.stack([(payload>>k)&3 for k in (0,2,4,6)],axis=2).reshape(len(bim),-1)[:,:len(fam)]
    assert not np.any(codes==1)
    doses=np.array([2.,np.nan,1.,0.])[codes]
    scores={}
    max_error=0.
    for weights in sorted((a.work/"grid/weights").glob("*.tsv")):
        model,pop=weights.stem.rsplit("-",1)
        out=a.work/("scores-"+weights.stem)
        java(a,"genotype-score","--bfile",a.data/"chr22","--weights",weights,"--missing","error","--genome-build","GRCh37","--out",out)
        native=next(p for p in out.glob("*.tsv") if p.open().readline().startswith("fid\tiid\tscore_sum"))
        rows=tsv(native)
        assert [(r["fid"],r["iid"]) for r in rows]==[(r[0],r[1]) for r in fam]
        weighted=np.zeros(len(fam))
        for w in tsv(weights):
            idx,ea,oa=target[w["variant"]]
            assert (ea,oa)==(w["ea"],w["oa"])
            weighted+=doses[idx]*float(w["weight"])
        obs=np.array([float(r["score_sum"]) for r in rows])
        max_error=max(max_error,float(np.max(np.abs(weighted-obs))))
        np.testing.assert_allclose(weighted,obs,rtol=1e-12,atol=1e-12)
        scores[model+"/"+pop]=weighted
    ids=[r[1] for r in fam]
    assert len(set(ids))==len(ids)
    names=list(scores)
    mat=np.stack(list(scores.values()),axis=1)
    def phenotype(label):
        lines=(a.data/("AFR_"+label+".dat")).read_text().splitlines()
        columns=lines[0].split()
        data=[dict(zip(columns,l.split())) for l in lines[1:]]
        return np.array([ids.index(r["IID"]) for r in data]),np.array([float(r["y"]) for r in data])
    train,y=phenotype("test")
    val,y_val=phenotype("valid")
    assert len(train)==len(val)==1000 and not set(train)&set(val)
    write(a.work/"train.tsv",[["sample","phenotype",*names],*[[ids[j],z,*mat[j]] for j,z in zip(train,y)]])
    write(a.work/"scale.tsv",[["sample",*names],*[[ids[j],*mat[j]] for j in train]])
    write(a.work/"apply.tsv",[["sample",*names],*[[ids[j],*mat[j]] for j in val]])
    args=["--scale-from",a.work/"scale.tsv","--apply",a.work/"apply.tsv"]
    out=a.work/"select"
    java(a,"prscsx","combine","--train",a.work/"train.tsv",*args,"--out",out)
    x=(mat-mat[train].mean(axis=0))/mat[train].std(axis=0,ddof=1)
    best=None
    models=tsv(out/"models.tsv")
    for model in models:
        cols=[i for i,n in enumerate(names) if n.split("/")[0]==model["model"]]
        design=np.column_stack((np.ones(len(train)),x[train][:,cols]))
        b=np.linalg.lstsq(design,y,rcond=None)[0]
        r2=1-np.sum((y-design@b)**2)/np.sum((y-y.mean())**2)
        assert abs(float(model["train_r2"])-r2)<1e-12
        if best is None or r2>best[0]:
            best=(r2,b,cols,model["model"])
    r2,b,cols,name=best
    expected=x[val][:,cols]@b[1:]
    model_scores=tsv(out/"scores.tsv")
    assert [r["sample"] for r in model_scores]==[ids[j] for j in val]
    prediction=np.array([float(r["weighted_score"]) for r in model_scores])
    np.testing.assert_allclose(prediction,expected,atol=1e-12,rtol=1e-12)
    np.testing.assert_allclose([float(r["score_plus_intercept"]) for r in model_scores],expected+b[0],atol=1e-12,rtol=1e-12)
    java(a,"prscsx","combine","--coefficients",out/"coefficients.tsv",*args,"--out",a.work/"transfer")
    np.testing.assert_allclose([float(r["weighted_score"]) for r in tsv(a.work/"transfer/scores.tsv")],prediction,atol=0,rtol=0)
    return dict(individuals=len(fam),component_scores=len(fam)*len(names),independent_score_max_error=max_error,
                train=len(train),validation=len(val),selected_model=name,train_r2=r2,
                validation_squared_correlation=float(np.corrcoef(expected,y_val)[0,1]**2),
                prediction_max_error=float(np.max(np.abs(expected-prediction))),supplied_weights_exact=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("home","work","jar","data","panels"):
        p.add_argument("--"+key,type=lambda s:Path(s).resolve(),required=True)
    a=p.parse_args()
    a.work.mkdir()
    prepare(a)
    cases=[("grid","v1.1.0","1kg",("EUR","AFR"),"study-grid"),("auto","2024-11","1kg",("EUR","AFR","EAS"),"auto"),
           ("ukbb","v1.1.0","ukbb",("EUR","EAS"),"1e-2",True),("demo","2024-11","1kg",("EUR","EAS"),"1e-2",True,True)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=dict(pool.map(lambda c:case(a,*c),cases))
    scores=downstream(a)
    def fail(name,code,*extra):
        out=a.work/name
        r=java(a,"prscsx","fit","--bim",a.data/"chr22.bim","--ref",a.panels/"1kg","--phi","auto","--chrom","22",
               "--out",out,*extra,expected=code)
        assert not (out/"weights").exists() and (out/"WARNINGS.md").is_file()
        return r.stderr.strip().splitlines()[0]
    controls={"missing_runtime":fail("missing",3,"--home",a.work/"absent","--profile","2024-11","--manifest",a.work/"auto.tsv")}
    duplicate=a.work/"duplicates.tsv";lines=(a.work/"auto.tsv").read_text().splitlines()
    duplicate.write_text("\n".join(lines+[lines[1]])+"\n")
    controls["duplicate_ancestry"]=fail("duplicate",2,"--home",a.home,"--profile","2024-11","--manifest",duplicate)
    q=dict(runs=runs,scoring=scores,controls=controls,jar_sha256=sha(a.jar))
    (a.work/"QUALIFICATION.json").write_text(json.dumps(q,indent=2)+"\n")
    print(json.dumps(scores))


if __name__=="__main__":
    main()
