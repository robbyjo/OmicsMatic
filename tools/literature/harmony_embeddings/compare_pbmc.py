"""Verify the packaged Python Harmony command against direct harmonypy and the upstream R PBMC matrix."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
import harmonypy


def rows(p):
    with (gzip.open(p,"rt") if p.suffix==".gz" else p.open()) as f:
        return list(csv.reader(f,delimiter="\t"))


def save(p,header,data):
    with p.open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(data)


def run(jar,ref,out):
    out.mkdir()
    matrix,metadata,reference=[rows(ref/n) for n in ("pbmc_3500_pcs.tsv.gz","pbmc_3500_meta.tsv.gz","pbmc_3500_pcs_harmony2.tsv.gz")]
    assert matrix[0]==reference[0] and metadata[0]==["donor","cell"]
    # Two barcodes recur across donors. Preserve the source donor and barcode together on both axes.
    ids=[d+":"+c for d,c in metadata[1:]]
    assert len(set(ids))==len(ids)==3500 and len({x[1] for x in metadata[1:]})==3498
    x=np.asarray(matrix[1:],dtype=float)
    expected_r=np.asarray(reference[1:],dtype=float)
    assert x.shape==expected_r.shape==(3500,30)
    data={"donor":np.array([d for d,_ in metadata[1:]]),"split":np.array([str(i%4) for i in range(len(ids))])}
    file,meta=out/"pcs.tsv",out/"meta.tsv"
    save(file,["obs_id",*matrix[0]],([id_,*row] for id_,row in zip(ids,matrix[1:])))
    save(meta,["obs_id","donor","split"],list(zip(ids,data["donor"],data["split"]))[::-1])
    java=["java","-jar",str(jar),"cell-embed","--method","harmony","--python",sys.executable]
    def call(name,opts,code=0,pc=file,md=meta):
        dest=out/name
        p=subprocess.run([*java,"--matrix",str(pc),"--metadata",str(md),"--out",str(dest),*opts],capture_output=True,text=True,timeout=160)
        if p.returncode!=code:
            raise RuntimeError(f"{name} returned {p.returncode}: {p.stderr} "+((dest/"external.log").read_text()[-900:] if (dest/"external.log").exists() else ""))
        if code:
            assert (dest/"WARNINGS.md").is_file() and not (dest/"results.tsv").exists()
        return dest
    metrics={}
    for name,keys,options,kwargs,seed in [
        ("official",["donor"],["--batch","donor","--seed","0"],{},0),
        ("zero-theta",["donor"],["--batch","donor","--theta","0","--seed","1"],dict(theta=0.0),1),
        ("two-covariates",["donor","split"],["--batch-columns","donor,split","--theta","1,2","--clusters","12","--iterations","3","--seed","5"],
         dict(theta=[1.0,2.0],nclust=12,max_iter_harmony=3),5)]:
        dest=call(name,options)
        got=rows(dest/"results.tsv")
        assert got[0]==["obs_id",*matrix[0]] and [r[0] for r in got[1:]]==ids
        y=np.array([r[1:] for r in got[1:]],dtype=float)
        direct=np.asarray(harmonypy.run_harmony(x,data,keys,random_state=seed,ncores=1,**kwargs).Z_corr)
        np.testing.assert_array_equal(y,direct)
        session=json.loads((dest/"session.json").read_bytes())
        assert session["batch_columns"]==keys and session["configured_parameters"]==kwargs and session["objective_harmony"]
        metrics[name]=dict(cells=len(ids),components=x.shape[1],direct_coordinates_exact=int(y.size),axes_match=True,shuffled_metadata_restored=True,
                           category_counts=session["category_counts"],clusters=session["clusters"])
        if name=="official":
            cor=[float(np.corrcoef(y[:,i],expected_r[:,i])[0,1]) for i in range(x.shape[1])]
            assert min(cor)>=0.99
            metrics[name].update(r_per_component_correlations=cor,published_threshold=0.99,minimum_r=min(cor))
    # A tiny square matrix tests both the unrelated neighbors default and the upstream axis ambiguity.
    small=out/"square.tsv";smallmeta=out/"square-meta.tsv"
    xs=np.array([[1.2,0.3,0.9,1.5],[0.1,1.6,1.4,0.2],[2.1,0.3,1.1,0.9],[0.7,2.0,1.2,0.3]])
    ii=["n1","n2","n3","n4"];labels=["a","b","a","b"]
    save(small,["obs_id","a","b","c","d"],([i,*r] for i,r in zip(ii,xs)))
    save(smallmeta,["obs_id","batch"],zip(ii,labels))
    d=call("square",["--batch","batch","--clusters","2"],pc=small,md=smallmeta)
    y=np.array([r[1:] for r in rows(d/"results.tsv")[1:]],dtype=float)
    z=harmonypy.run_harmony(xs.T,{"batch":np.array(labels)},["batch"],nclust=2,random_state=1,ncores=1)
    np.testing.assert_array_equal(y,np.asarray(z.Z_corr))
    metrics["square"]=dict(cells=4,components=4,direct_coordinates_exact=16)
    diagnostics=[]
    for name,opts in [("missing-column",["--batch","missing"]),("duplicate-column",["--batch-columns","donor,donor"]),
                      ("bad-theta",["--batch-columns","donor,split","--theta","1,2,3"])]:
        call(name,opts,2);diagnostics.append(name)
    for name, contents in [("missing-cell",list(zip(ii,labels))[:-1]),("duplicate-cell",list(zip(ii,labels))+[("n1","a")]),("blank-label",list(zip(ii,["a","","a","b"])))]:
        wrong=out/(name+".tsv");save(wrong,["obs_id","batch"],contents)
        call(name,["--batch","batch","--clusters","2"],2,small,wrong);diagnostics.append(name)
    with jar.open("rb") as f:digest=hashlib.file_digest(f,"sha256").hexdigest()
    return dict(controls=metrics,failed_with_action_and_no_result=diagnostics,jar_sha256=digest,
                packages={n:importlib.metadata.version(n) for n in ("numpy","harmonypy")},
                reference_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in ref.glob("*.gz")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","reference","output"):parser.add_argument("--"+key,type=Path,required=True)
    a=parser.parse_args()
    result=run(a.jar.resolve(),a.reference.resolve(),a.output.resolve())
    (a.output/"comparisons.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))
