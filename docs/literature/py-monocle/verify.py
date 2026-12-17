"""Independent reference for the P024 root search."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy import stats
import anndata as ad

PINS = {
    "_de_genes.py": "0ad983a5589b820f77bc605deec728544fa77dda14843792cdbfc8e94c9fdfa9",
    "_learn_graph.py": "921d3fea384ee54ccf1ac26e2c661c68f77e0d9812f12cd0da692ff9b8175fb3",
    "_order_cells.py": "1f9da8ed9c2bd22d5934f63c53a29d430dc257157698cbc5da555c3e68686552",
    "_stats.py": "bbeb0b7bb02bbb1944d969046e915e154c13befd90a7898135d9319b3e5b68b8",
    "_utils.py": "7af95f95f7e053d6ab2d8c39a93e42d883fac0c0560ab6e4fc8b9e1ba0103649",
    "_version.py": "ae739b3e3b817044ada923b44ba82c752fe8b7c2133908d58fff8fd4b5146298",
    "__init__.py": "482976e83e58810c928c86fb115d8c80013f08729d1dced187c6163bb644738e"
}


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load_source(package):
    import importlib.util
    for filename,expected in PINS.items():
        if digest(package/filename)!=expected:
            raise ValueError("Use the pinned original py_monocle source")
    spec = importlib.util.spec_from_file_location("py_monocle",package/"__init__.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def direct(data, pm, paper=False, limit=20):
    umap = data.obsm["X_umap"]
    obs = data.obs
    indices = []
    for i,(stage,status,mci,cerad,age) in enumerate(
            zip(obs.Braak,obs.dementia,obs.MCI,obs.CERAD,obs.age)):
        if stage==0 and status==0 and mci==0 and cerad==1:
            if paper or (age<=70 and umap[i,0]>19 and umap[i,1]>1):
                indices.append(i)
    roots = np.array(indices)
    np.random.seed(42)
    if len(roots)>limit:
        roots = np.random.choice(roots,limit,replace=False)
    scored = np.where(obs.Braak.values > -1)[0]
    rs = []
    best = None
    for trial,root in enumerate(roots):
        proj, tree, centers = pm.learn_graph(matrix=umap,clusters=None)
        pt = pm.order_cells(umap,centers,projected_points=proj,mst=tree,root_cells=root)
        r = stats.pearsonr(pt[scored],obs.Braak.values[scored])[0]
        if not np.isfinite(r):
            raise ValueError("Undefined upstream correlation")
        if best is None or r>max(rs):
            best = pt.copy()
        rs.append(float(r))
        print("Reference iteration",trial+1, "of",len(roots),flush=True)
    return dict(eligible=len(indices),scored=len(scored),roots=roots,correlations=np.array(rs),pseudotime=best)


def accelerated_reference(data,pm):
    """Compute the paper profile from unique root nodes with a single fitted graph."""
    from scipy.spatial.distance import cdist
    from py_monocle._utils import create_projected_graph,find_nearest_principal_nodes
    import networkx as nx
    x = data.obsm["X_umap"]
    b = data.obs
    allowed = np.flatnonzero((b.Braak==0)&(b.CERAD==1)&(b.MCI==0)&(b.dementia==0))
    draws = np.random.RandomState(42).choice(allowed,200,replace=False)
    proj,tree,centers = pm.learn_graph(x,clusters=None)
    graph = create_projected_graph(x,proj,centers,tree)
    principal = np.argmin(cdist(x[draws],centers),axis=1)
    np.testing.assert_array_equal(principal,find_nearest_principal_nodes(x[draws],centers).ravel())
    resolved = find_nearest_principal_nodes(centers[principal],x).ravel()
    measured = b.Braak.values>=0
    scores = {}
    winner = None
    for node in dict.fromkeys(resolved):
        dist = nx.single_source_dijkstra_path_length(graph,int(node),weight="weight")
        y = np.array([dist[i] for i in range(len(x))])
        score = float(stats.pearsonr(y[measured],b.Braak.values[measured])[0])
        if not scores or score>max(scores.values()):
            winner = y
        scores[node] = score
    return dict(eligible=len(allowed),scored=int(measured.sum()),roots=draws,
                correlations=np.array([scores[n] for n in resolved]),pseudotime=winner,
                resolved_nodes=len(scores))


def check(flag,message):
    if not flag:
        raise RuntimeError(message)


def verify(args,wd):
    import pandas as pd
    import subprocess
    source = digest(args.input)
    check(source=="2fcb2f9fcd2595fd9402e49a3751469ba9764937a7d948d4a9195ffcdb2ea545",
          "Provide the original Microglia_umap.h5ad")
    pm = load_source(args.package)
    data = ad.read_h5ad(args.input)
    results = dict(jar_sha256=digest(args.jar),input_sha256=source,package_sha256=PINS,seed=42)
    def run(folder,profile,extra=(),code=0,path=None,python=None):
        dest = wd/folder
        cmd = [args.java,"-jar",args.jar,"py-monocle","search","--profile",profile,"--out",dest,
               "--python",python or sys.executable,"--input",path or args.input,"--package",args.package,
               "--no-log","--no-config",*extra]
        sub = subprocess.run(cmd,capture_output=True,cwd=wd,errors='replace')
        check(sub.returncode==code,(code,sub.returncode,sub.stdout[-340:],sub.stderr[-700:]))
        if code:
            check(('SKIP3' if code==3 else 'FAIL2') in (sub.stdout+sub.stderr),"Missing diagnostic")
            check(not (dest/"pseudotime.tsv").exists(),"Rejected output retained")
        return dest

    def compare(dataset,dest,expected):
        def read(file):
            return pd.read_csv(dest/file,sep="\t",keep_default_na=False,dtype={"root":str,"cell":str},
                               float_precision="round_trip")
        trials = read("trials.tsv")
        chosen = read("selection.tsv").iloc[0]
        output = read("pseudotime.tsv")
        idx = int(np.argmax(expected["correlations"]))
        np.testing.assert_array_equal(trials.row_index,expected["roots"])
        np.testing.assert_array_equal(trials.root,dataset.obs_names[expected["roots"]])
        np.testing.assert_allclose(trials.pearson_r,expected["correlations"],rtol=0,atol=1.e-12)
        np.testing.assert_array_equal(output.cell,dataset.obs_names)
        np.testing.assert_array_equal(output.scored,dataset.obs.Braak>-1)
        np.testing.assert_allclose(output.pseudotime,expected["pseudotime"],rtol=0,atol=1.e-11)
        check(chosen.root==trials.root.iloc[idx] and chosen.trial==idx+1,"Wrong winner or tie")
        check(chosen.eligible==expected["eligible"] and chosen.scored==expected["scored"],"Incorrect eligibility")
        return dict(cells=len(output),eligible=int(chosen.eligible),scored=int(chosen.scored),
                    trial_count=len(trials),winning_trial=idx+1,tied_trials=int(chosen.ties),
                    max_r=float(chosen.pearson_r),min_r=float(trials.pearson_r.min()),
                    max_abs_r_error=float(np.max(np.abs(trials.pearson_r-expected["correlations"]))),
                    max_abs_time_error=float(np.max(np.abs(output.pseudotime-expected["pseudotime"]))))

    run("missing","paper",code=3,python=wd/"missing-python")
    run("ambiguous","undefined",code=2)
    results["exit_checks"] = [0,3,2]
    notebook = run("notebook","notebook")
    if args.reference:
        with np.load(args.reference,allow_pickle=False) as f:
            ref = dict(f)
        check(len(ref["correlations"])==20,"Expected 20 independent refits")
    else:
        ref = direct(data,pm)
    results["notebook"] = compare(data,notebook,ref)
    print("Checked 20 graph refits",flush=True)
    paper = run("paper","paper")
    expected = accelerated_reference(data,pm)
    results["paper"] = compare(data,paper,expected)
    results["paper"]["resolved_nodes"] = expected["resolved_nodes"]
    print("Checked all 200 paper draws",flush=True)
    # Exercise actual per-trial fitting with an independently generated small fixture.
    n=480
    rng=np.random.default_rng(778)
    xy=rng.normal(0,.6,(n,2))+[20,2]
    obs=pd.DataFrame(dict(Braak=np.arange(n)%7,CERAD=1,dementia=0,MCI=0,age=65),
                     index=["id"+str(i) for i in range(n)])
    syn=ad.AnnData(X=np.zeros((n,1),dtype=np.float32),obs=obs,obsm={"X_umap":xy})
    file = wd/"synthetic.h5ad"
    syn.write_h5ad(file)
    actual = run("synthetic","notebook",["--trials","3","--graph","refit"],path=file)
    results["synthetic_refit"] = compare(syn,actual,direct(syn,pm,limit=3))
    return results


if __name__=="__main__":
    import tempfile
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("java","jar","package","input","out","reference"):
        parser.add_argument("--"+key,required=key!="reference",type=lambda p:Path(p).resolve())
    args=parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        result=verify(args,Path(temp))
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print("All comparisons passed")
