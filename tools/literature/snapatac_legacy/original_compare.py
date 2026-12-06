"""Execute published SnapATAC comparisons on the actual command line and verify all values."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy import io
from scipy.spatial.distance import pdist


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(2 << 20),b""):
            h.update(block)
    return h.hexdigest()


def table(path):
    return pd.read_csv(path,sep="\t",keep_default_na=False)


def numbers(a, b, atol=1e-10, rtol=1e-10):
    a,b = np.asarray(a,dtype=float),np.asarray(b,dtype=float)
    if a.shape!=b.shape or not np.allclose(a,b,rtol=rtol,atol=atol,equal_nan=True):
        raise ValueError(f"Numeric difference for {a.shape}/{b.shape}: max abs {np.nanmax(np.abs(a-b))}")
    finite = np.isfinite(a) & np.isfinite(b)
    return dict(values=int(a.size), max_abs=float(np.max(np.abs(a[finite]-b[finite]))) if finite.any() else None,
                finite=int(finite.sum()),atol=atol,rtol=rtol)


def axes(left,right,names):
    for name in names:
        if not np.array_equal(left[name],right[name]):
            raise ValueError("Mismatch in exact original row order or identifiers: "+name)


def compare_exchange(a,b):
    if sha(a/"features.tsv")!=sha(b/"features.tsv") or sha(a/"cells.tsv")!=sha(b/"cells.tsv"):
        raise ValueError("Changed feature coordinates or cell IDs")
    x,y = (io.mmread(v/"matrix.mtx").tocsc() for v in (a,b))
    x.sort_indices();y.sort_indices()
    if x.shape!=y.shape or not np.array_equal(x.indices,y.indices) or not np.array_equal(x.indptr,y.indptr) or not np.array_equal(x.data,y.data):
        raise ValueError(f"Matrix changed shape, stored zeros, positions or values: {x.shape}/{y.shape}, {x.nnz}/{y.nnz}")
    return dict(features=int(x.shape[0]),cells=int(x.shape[1]),stored=int(x.nnz),zeros=int(sum(x.data==0)),all_spatial_and_cell_identifiers_equal=True,all_sparse_coordinates_and_values_equal=True)


def emb_table(a,b):
    aa,bb = table(a),table(b)
    axes(aa,bb,["cell"])
    return aa.iloc[:,1:].to_numpy(float),bb.iloc[:,1:].to_numpy(float)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["demo","paired","cortex"])
    p.add_argument("--workspace",type=Path,required=True)
    p.add_argument("--rscript",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    w, jar, dest = a.workspace.resolve(),a.jar.resolve(),a.out.resolve()
    dest.mkdir(parents=True,exist_ok=False)
    direct = w/"results"/("direct-"+a.mode)
    env = dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    results = {}

    def run(op, label, *flags):
        output = dest/label
        args = ["java","-Xmx7g","-jar",str(jar),"snapatac",op,*map(str,flags),"--out",str(output)]
        if op in ("extract","diffusion","links-r"):
            args+=["--rscript",str(a.rscript)]
        with (dest/(label+".log")).open("wb") as log:
            status = subprocess.run(args,env=env,stdout=log,stderr=log).returncode
        if status:
            raise ValueError(f"{op}/{label} exit {status}: "+(dest/(label+".log")).read_text(errors="replace")[-1200:])
        return output

    def inputs(d):
        return ["--matrix",d/"matrix.mtx","--features",d/"features.tsv","--cells",d/"cells.tsv"]

    if a.mode=="demo":
        combinations = [
            ("snap-bmat","snap-file",w/"source/inst/extdata/demo.snap","bmat"),
            ("snap-pmat","snap-file",w/"source/inst/extdata/demo.snap","pmat"),
            ("rdata-bmat","snap-rdata",w/"source/data/demo.sp.rda","bmat"),
            ("rdata-pmat","snap-rdata",w/"source/data/demo.sp.rda","pmat"),
            ("rds-bmat","snap-rds",direct/"demo.rds","bmat"),
        ]
        for label,flag,file,slot in combinations:
            flags = ["--"+flag,file,"--slot",slot]
            if flag=="snap-file" and slot=="bmat":
                flags+=["--bin-size","100000"]
            if flag=="snap-rdata":
                flags+=["--object-name","demo.sp"]
            answer = run("extract",label,*flags)
            results[label] = compare_exchange(direct/("rdata-bmat" if label=="rds-bmat" else label),answer)
    if a.mode=="paired":
        d = w/"interchange/paired"
        expected = table(direct/"links.tsv")
        for mode in ["links","links-r"]:
            obs = table(run(mode,mode,*inputs(d),"--expression",d/"expression.tsv","--windows",d/"windows.tsv")/"links.tsv")
            assert list(expected.columns)==list(obs.columns)
            axes(expected,obs,["gene","feature","chromosome","start","end","strand"])
            results[mode] = dict(source_rows=len(expected),genes=int(expected.gene.nunique()),complete_key_order=True,
                    fit={name:numbers(expected[name],obs[name],1e-8,1e-8) for name in ["beta","stde","zvalue","Pval","logPval"]})
        results["source"] = json.loads((d/"preparation.json").read_text())
    if a.mode=="cortex":
        raw = run("extract","counts","--snap-file",w/"interchange/cortex/cortex-5kb.snap","--bin-size","5000")
        results["extract"] = compare_exchange(direct/"counts",raw)
        filtered = run("binarize","filtered",*inputs(raw),"--blacklist",w/"refs/mm10-blacklist.bed.gz",
                       "--exclude-chromosome","random|chrM","--coverage-quantile","0.95")
        results["binarize"] = compare_exchange(direct/"filtered",filtered)
        results["original_filter"] = table(direct/"filter-summary.tsv").iloc[0].to_dict()
        for case in ("full","rectangular"):
            opts=[] if case=="full" else ["--query-cells",direct/"query-cells.tsv","--reference-cells",direct/"landmark-cells.tsv"]
            out=run("jaccard","jaccard-"+case,*inputs(filtered),*opts)
            a1,b1=table(direct/("jaccard-"+case+".tsv")),table(out/"jaccard.tsv")
            assert list(a1)==list(b1)
            axes(a1,b1,["cell"])
            a2,b2=table(direct/("coverage-"+case+".tsv")),table(out/"coverage.tsv")
            axes(a2,b2,["axis","cell"])
            results["jaccard-"+case] = dict(query=len(a1),reference=len(a1.columns)-1,coverage=numbers(a2.p,b2.p),
                similarity=numbers(a1.iloc[:,1:],b1.iloc[:,1:]))
        for case in ("full","extension"):
            opts=[] if case=="full" else ["--landmarks",direct/"landmark-cells.tsv","--query-chunk","48"]
            out = run("diffusion","diffusion-"+case,*inputs(filtered),*opts,"--seed",17,"--eigs",8,"--knn-dims",8,"--neighbors",10,"--umap-dims",8)
            d = direct/case
            a1,b1 = emb_table(d/"diffusion.tsv",out/"diffusion.tsv")
            signs = np.where(np.sum(a1*b1,axis=0)<0,-1,1)
            a2,b2 = emb_table(d/"umap.tsv",out/"umap.tsv")
            ea,eb = table(d/"neighbors.tsv"),table(out/"neighbors.tsv")
            axes(ea,eb,["cell","neighbor"])
            results["diffusion-"+case] = dict(diffusion=numbers(a1,b1*signs,1e-7,1e-7),signs=signs.tolist(),
                eigenvalues=numbers(table(d/"eigenvalues.tsv").eigenvalue,table(out/"eigenvalues.tsv").eigenvalue),
                regression=numbers(table(d/"regression.tsv").coefficient,table(out/"regression.tsv").coefficient),
                knn_weights=numbers(ea.weight,eb.weight),knn_all_edges_equal=True,
                umap_coordinates=numbers(a2,b2,1e-6,1e-6),umap_pair_distances=numbers(pdist(a2),pdist(b2),1e-6,1e-6))
        results["source"]=json.loads((w/"interchange/cortex/preparation.json").read_text())
    receipt=dict(status="PASS",mode=a.mode,producer_sha256=sha(jar),producer_bytes=jar.stat().st_size,comparisons=results)
    (dest/"comparison.json").write_text(json.dumps(receipt,indent=2,default=lambda x:x.item())+"\n")


if __name__=="__main__":
    main()
