"""Compare packaged graph coordinates and weights to released BBKNN outputs."""
import argparse
import ast
import csv
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from scipy.io import mmread
import numpy as np


def graph_compare(expected, actual):
    a=mmread(str(expected)).tocsr()
    b=mmread(str(actual)).tocsr()
    a.sort_indices();b.sort_indices()
    if a.shape!=b.shape:raise AssertionError("different graph shape")
    patt_a=a.copy();patt_b=b.copy()
    patt_a.data[:]=1;patt_b.data[:]=1
    shared=int(patt_a.multiply(patt_b).nnz)
    delta=(a-b).tocoo()
    return {"shape":list(a.shape),"original_nnz":int(a.nnz),"packaged_nnz":int(b.nnz),"shared_edges":shared,
            "identical_coordinates":shared==a.nnz==b.nnz,
            "max_abs_weight_difference":float(np.max(np.abs(delta.data))) if delta.nnz else 0.,
            "differing_weights_or_coordinates":int(np.count_nonzero(delta.data))}


def cell_ids(path):
    with open(path,encoding="utf-8",newline="") as f:
        return [(r["cell"],r["batch"]) for r in csv.DictReader(f,delimiter="\t")]


def launch(entry):
    args,edition,name,kw=entry
    ref=args.references/("ref-"+edition)
    results=json.loads((ref/"results.json").read_text())
    source="base" if name in ("h5ad","extra-metadata","pc-slice","missing-cell","duplicate-cell") else name
    if source=="base":source="one-pc" if name=="pc-slice" else "default"
    folder=args.output/(edition+"-"+name)
    target=ref/source
    meta=ref/"metadata.tsv"
    embed=ref/"embedding.tsv" if source!="ties" else target/"embedding.tsv"
    if name in ("extra-metadata","missing-cell","duplicate-cell"):meta=args.output/(edition+"-"+name+".tsv")
    if name=="pc-slice":embed=args.output/(edition+"-pc-slice.tsv")
    labels={k:v for k,v in cell_ids(ref/"metadata.tsv")}
    with open(ref/"embedding.tsv",newline="") as f:order=[r[0] for r in list(csv.reader(f,delimiter="\t"))[1:]]
    opts={"edition":edition,"python":args.runtimes/edition/"bin/python","batch-col":"batch"}
    if name=="h5ad":opts.update(h5ad=ref/"embedding.h5ad")
    else:opts.update(embedding=embed,metadata=meta)
    for k,v in kw.items():
        key={"n_trees":"n-trees","annoy_n_trees":"n-trees"}.get(k,k.replace("_","-"))
        opts[key]=str(v).lower() if isinstance(v,bool) else str(v)
    cmd=[str(args.java),"-Xmx256m","-jar",str(args.jar),"bbknn","original"]
    for k,v in opts.items():cmd+=["--"+k,str(v)]
    cmd+=["--out",str(folder)]
    result=subprocess.run(cmd,capture_output=True,env=dict(os.environ,NUMBA_NUM_THREADS="2",OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1"),timeout=300)
    code=result.returncode
    errors=results[source]["status"]=="error" or name in ("missing-cell","duplicate-cell")
    if errors:
        assert code==2,(edition,name,code)
        assert not (folder/"distances.mtx").exists()
        return {"status":"matching_failure","exit_code":code}
    if code:raise AssertionError((code,(folder/"WARNINGS.md").read_text()[:650]))
    assert cell_ids(folder/"cells.tsv")==[(i,labels[i]) for i in order]
    actual=json.loads((folder/"runtime.json").read_text())["upstream_parameters"]
    for key in ["n_neighbors","method","metric","n_pcs"]:assert actual[key]==results[source]["params"][key],key
    for key in ["trim","computation"]:assert actual["bbknn"][key]==results[source]["params"]["bbknn"][key],key
    rows={k:graph_compare(target/(k+".mtx"),folder/(k+".mtx")) for k in ["distances","connectivities"]}
    for k,v in rows.items():assert v["identical_coordinates"] and v["max_abs_weight_difference"]<1e-6,(k,v)
    return {"status":"matched","n_cells":len(order),"reported_neighbors":actual["n_neighbors"],
            "original_trim_parameter":actual["bbknn"]["trim"],"graphs":rows}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("java","jar","references","runtimes","oracle","output"):p.add_argument("--"+flag,type=Path,required=True)
    options=p.parse_args();options.output.mkdir()
    body=ast.parse(options.oracle.read_text()).body
    node=next(x.value for x in body if isinstance(x,ast.Assign) and getattr(x.targets[0],"id","")=="CASES")
    settings=ast.literal_eval(node)
    jobs=[]
    for edition in ["1.4.1","1.5.1"]:
        ref=options.references/("ref-"+edition)
        jobs.extend((options,edition,name,kw) for name,kw in settings.items() if not (edition=="1.4.1" and name=="pynd"))
        rows=(ref/"metadata.tsv").read_text().splitlines()
        for extra,data in [("extra-metadata",rows+["not-an-embedded-cell\tD"]),("missing-cell",rows[:-1]),("duplicate-cell",rows+[rows[-1]])]:
            (options.output/(edition+"-"+extra+".tsv")).write_text("\n".join(data)+"\n")
            jobs.append((options,edition,extra,{}))
        emb=(ref/"embedding.tsv").read_text().splitlines()
        bad=[emb[0]]+["\t".join(r.split("\t")[:-1]+["unused-coordinate"]) for r in emb[1:]]
        (options.output/(edition+"-pc-slice.tsv")).write_text("\n".join(bad)+"\n")
        jobs.extend([(options,edition,"h5ad",{}),(options,edition,"pc-slice",settings["one-pc"])])
    def safe(entry):
        try: return entry[1]+"/"+entry[2],launch(entry)
        except Exception as exc: return entry[1]+"/"+entry[2],{"status":"discrepancy","message":repr(exc)}
    with ThreadPoolExecutor(max_workers=3) as workers:
        results=dict(workers.map(safe,jobs))
    digest=hashlib.sha256()
    with options.jar.open("rb") as handle:
        for block in iter(lambda:handle.read(2**20),b""):digest.update(block)
    (options.output/"comparison.json").write_text(json.dumps({"jar_sha256":digest.hexdigest(),"runs":results},indent=2)+"\n")
    errors=[(k,v) for k,v in results.items() if v["status"]=="discrepancy"]
    print("runs",len(results),"discrepancies",errors)
    raise SystemExit(bool(errors))
