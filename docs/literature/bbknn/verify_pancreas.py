from pathlib import Path
import argparse,json,hashlib,subprocess,sys,os
import numpy as np
from scipy.io import mmread
import h5py


def compare(path_a,path_b):
    a=mmread(str(path_a)).tocsr();b=mmread(str(path_b)).tocsr()
    assert a.shape==b.shape
    a.sort_indices();b.sort_indices()
    aa=a.copy();bb=b.copy();aa.data[:]=1;bb.data[:]=1
    shared=int(aa.multiply(bb).nnz)
    d=a-b; delta=float(np.max(np.abs(d.data))) if d.nnz else 0.
    matched = a.multiply(bb)-b.multiply(aa)
    matched_max=float(np.max(np.abs(matched.data))) if matched.nnz else 0.
    union=a.nnz+b.nnz-shared
    return {"cells":a.shape[0],"source_nnz":int(a.nnz),"replay_nnz":int(b.nnz),"shared_edges":shared,
            "edge_jaccard":float(shared/union if union else 1),"max_abs_any_weight":delta,"max_abs_shared_weight":matched_max}


if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("jar","java","stage","input","output"):
        p.add_argument("--"+k,required=True,type=Path)
    args=p.parse_args();args.output.mkdir()
    digest=hashlib.sha256()
    with args.jar.open('rb') as j:
        for b in iter(lambda:j.read(2**20),b""):digest.update(b)
    out={"jar_sha256":digest.hexdigest(),"comparisons":{}}
    for ver in ["1.4.1","1.5.1"]:
        orig=args.stage/("pancreas-ref-"+ver)
        out["comparisons"][ver]={}
        for n,extra in [("default",[]),("exact",["--approx","false","--metric","euclidean","--use-faiss","false"])]:
            target=args.output/(ver+"-"+n)
            cmd=[str(args.java),"-Xmx256m","-jar",str(args.jar),"bbknn","original","--edition",ver,
                 "--h5ad",str(args.input),"--batch-col","batch","--python",str(args.stage/ver/"bin/python"),
                 "--out",str(target)]+extra
            result=subprocess.run(cmd,env=dict(os.environ,NUMBA_NUM_THREADS="2",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="2"),capture_output=True,timeout=600)
            assert result.returncode==0,(result.returncode,result.stderr.decode(errors="replace")[-450:])
            rt=json.loads((target/"runtime.json").read_text())
            assert rt["n_cells"]==14693 and rt["n_batches"]==4 and rt["n_embedding_dimensions_used"]==50
            record={key:compare(orig/n/(key+".mtx"),target/(key+".mtx")) for key in ("distances","connectivities")}
            if n=="exact":
                assert all(r["edge_jaccard"]==1 and r["max_abs_any_weight"]<1e-6 for r in record.values()),record
            out["comparisons"][ver][n]=record
    (args.output/"pancreas-comparison.json").write_text(json.dumps(out,indent=2)+"\n")
    print(json.dumps(out))
