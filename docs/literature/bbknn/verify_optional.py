"""Check optional original FAISS, runtime skips and failed-input reporting."""
from pathlib import Path
import json,os,subprocess,sys
import anndata
import bbknn
import numpy as np
from scipy.io import mmread

stage=Path(sys.argv[1]);jar=Path(sys.argv[2]);edition=sys.argv[3];out=Path(sys.argv[4]);out.mkdir()
ref=stage/("ref-"+edition);py=stage/edition/"bin/python"
def invoke(name,args,add_faiss=True):
    dest=out/name
    cmd=["/usr/bin/java","-Xmx256m","-jar",str(jar),"bbknn","original","--edition",edition,
         "--h5ad",str(ref/"embedding.h5ad"),"--python",str(py),"--out",str(dest)]
    # Omit the first --python for a deliberately different runtime.
    if "--python" in args:
        at=cmd.index("--python");del cmd[at:at+2]
    env=dict(os.environ,OMP_NUM_THREADS="1",NUMBA_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1")
    if not add_faiss:env.pop("PYTHONPATH",None)
    done=subprocess.run(cmd+args,env=env,capture_output=True,timeout=150)
    warnings=(dest/"WARNINGS.md").read_text() if (dest/"WARNINGS.md").exists() else ""
    return dest,done.returncode,warnings

records={}
for k in (1,2):
    a=anndata.read_h5ad(ref/"embedding.h5ad")
    bbknn.bbknn(a,batch_key="batch",approx=False,metric="euclidean",use_faiss=True,neighbors_within_batch=k)
    assert a.uns["neighbors"]["params"]["bbknn"]["computation"]=="faiss"
    name="faiss-k"+str(k)
    dest,status,notes=invoke(name,["--approx","false","--metric","euclidean","--use-faiss","true","--neighbors-within-batch",str(k)])
    assert status==0,notes
    maxd={}
    for key in ("distances","connectivities"):
        m=a.obsp[key].tocsr();n=mmread(str(dest/(key+".mtx"))).tocsr();m.sort_indices();n.sort_indices()
        assert np.array_equal(m.indptr,n.indptr) and np.array_equal(m.indices,n.indices)
        delta=float(np.max(np.abs(m.data-n.data))) if m.nnz else 0.;assert delta<1e-6,(name,key,delta)
        maxd[key]=delta
    records[name]={"exit":status,"backend":"faiss-cpu 1.7.4","max_abs_weight":maxd}
for tag,args,expected,note in [
    ("fallback",["--approx","false","--use-faiss","true","--metric","euclidean"],0,"cKDTree"),
    ("wrong-edition",["--python",str(stage/("1.4.1" if edition=="1.5.1" else "1.5.1")/"bin/python")],3,"--python"),
    ("timeout",["--timeout-seconds","1"],2,"timeout-seconds"),
    ("missing-representation",["--use-rep","missing"],2,"--use-rep")]:
    dest,code,notes=invoke(tag,args,False)
    assert code==expected and note in notes,(tag,code,notes)
    assert (dest/"distances.mtx").exists()==(code==0)
    records[tag]={"exit":code,"verified_diagnostic":note}
(out/"extra-comparison.json").write_text(json.dumps(records,indent=2)+"\n")
