"""Compare packaged membership at every resolution with the atlas authors' published sweep."""
import argparse
import csv
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import h5py
import igraph
import leidenalg
import numpy as np
from scipy.sparse import csr_matrix, triu


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def tsv(path):
    with path.open(newline="",encoding="utf8") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def graph_inputs(root,name,ids,edges,weights):
    nodes,graph=root/(name+"-nodes.tsv"),root/(name+"-graph.tsv")
    with nodes.open("w",encoding="utf8") as f:
        f.write("obs_id\n")
        f.writelines(v+"\n" for v in ids)
    with graph.open("w",encoding="utf8") as f:
        f.write("source\ttarget\tweight\n")
        for (i,j),w in zip(edges,weights,strict=True):
            f.write(f"{ids[i]}\t{ids[j]}\t{float(w)}\n")
    return ["--nodes",str(nodes),"--graph",str(graph)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("--java",default="java")
    args=p.parse_args()
    root=args.root.resolve()
    runs=root/"cases"
    runs.mkdir()
    jar=args.jar.resolve()
    seed=17
    with h5py.File(root/"pbmc.h5ad") as data:
        ids=[x.decode() for x in data["obs"]["index"]]
        g=data["uns/neighbors/connectivities"]
        matrix=csr_matrix(tuple(g[k][:] for k in ("data","indices","indptr")),shape=(len(ids),len(ids)))
        assert (matrix!=matrix.T).nnz==0 and np.all(matrix.diagonal()==0)
        upper=triu(matrix,k=1,format="coo")
        pairs=sorted(zip(upper.row.tolist(),upper.col.tolist(),map(float,upper.data)))
    edges=[(i,j) for i,j,w in pairs]
    weights=[w for i,j,w in pairs]
    graph=igraph.Graph(n=len(ids),edges=edges,edge_attrs={"weight":weights})
    base=graph_inputs(root,"pbmc",ids,edges,weights)
    def run(name,inputs,options,expected=0,method="leiden"):
        out=runs/name
        result=subprocess.run([args.java,"-jar",str(jar),"cell-embed","--method",method,
                               "--python",sys.executable,*inputs,*options,"--seed",str(seed),"--out",str(out)],
                              capture_output=True,text=True,errors="replace")
        assert result.returncode==expected,(name,result.stderr, out.joinpath("external.log").read_text(errors="replace")[-1000:] if out.joinpath("external.log").exists() else "")
        return out
    source=root/"author_leiden.py"
    assert digest(source)=="df06debb9af446f491566f6c221d309fb5b43c95754e165ce080ac642eb5b8d8"
    spec=importlib.util.spec_from_file_location("atlas_reference",source)
    author=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(author)
    # The authors do not fix the seed. Set only the real Optimiser's RNG at construction.
    def seeded_optimizer():
        opt=leidenalg.Optimiser()
        opt.set_rng_seed(seed)
        return opt
    author.la=SimpleNamespace(Optimiser=seeded_optimizer,CPMVertexPartition=leidenalg.CPMVertexPartition)
    resolutions=[1e-9,1e-7,1e-5,0.0001,0.001,0.005,0.01,0.05,0.1,0.5]
    def sweep(values,cutoff):
        return ["--objective","cpm","--resolution-sweep",",".join(str(x) for x in values),"--split-ratio",str(cutoff)]
    out=run("atlas-sweep",base,sweep(resolutions,20))
    arrays,counts=author.leiden_sweep(graph,resolutions,20)
    rows=tsv(out/"sweep.tsv")
    assert list(arrays)==[float(r["resolution"]) for r in rows] and len(rows)>1
    calls=tsv(out/"sweep-memberships.tsv")
    assert len(calls)==len(ids)*len(rows)
    for step,(v,ref) in enumerate(arrays.items()):
        rows_at=calls[step*len(ids):(step+1)*len(ids)]
        assert [float(r["resolution"]) for r in rows_at]==[v]*len(ids)
        assert [r["obs_id"] for r in rows_at]==ids and [int(r["cluster"]) for r in rows_at]==ref.tolist()
        s=rows[step]
        assert (int(s["size_0"]),int(s["size_1"]),int(s["n_clusters"]))==(counts[v][0],counts[v][1],len(counts[v]))
        ratio=counts[v][0]/counts[v][1] if counts[v][1] else None
        assert (float(s["ratio"]) if s["ratio"] else None)==ratio
        assert int(s["qualified"])==int(ratio is not None and ratio<20)
    chosen=list(arrays)[-1]
    assert rows[-1]["qualified"]=="1"
    def labels(folder):
        calls=tsv(folder/"results.tsv")
        assert [r["obs_id"] for r in calls]==ids
        numeric=[float(r["cluster"]) for r in calls]
        assert all(v.is_integer() and v>=0 for v in numeric)
        return [int(v) for v in numeric]
    assert labels(out)==arrays[chosen].tolist()
    direct={}
    for name,cls in [("rb",leidenalg.RBConfigurationVertexPartition),("cpm",leidenalg.CPMVertexPartition)]:
        opts=["--resolution","0.01"]
        if name=="cpm":
            opts+=["--objective","cpm"]
        calls=labels(run(name,base,opts))
        ref=leidenalg.find_partition(graph,cls,weights="weight",resolution_parameter=0.01,seed=seed,n_iterations=2)
        assert calls==ref.membership
        direct[name]=len(set(calls))
    # A 20-cell clique plus one explicit isolate has exactly the paper's boundary ratio.
    boundary_ids=[str(i) for i in range(21)]
    boundary_edges=[(i,j) for i in range(20) for j in range(i+1,20)]
    test=graph_inputs(root,"boundary",boundary_ids,boundary_edges,[1.0]*len(boundary_edges))
    rejected=run("equal-cutoff",test,sweep([1e-9,1e-5],20),2)
    assert not (rejected/"results.tsv").exists() and "No resolution met" in (rejected/"WARNINGS.md").read_text()
    assert [r["ratio"] for r in tsv(rejected/"sweep.tsv")]==["20.0","20.0"]
    accepted=run("above-cutoff",test,sweep([1e-9],21))
    assert tsv(accepted/"sweep.tsv")[0]["qualified"]=="1"
    reversed_grid=run("reversed-grid",base,sweep([0.1,0.01],20),2)
    assert "increasing" in (reversed_grid/"WARNINGS.md").read_text() and not (reversed_grid/"results.tsv").exists()
    run("wrong-method",base,["--objective","cpm"],2,"louvain")
    print(json.dumps(dict(published_graph_sha256=digest(root/"pbmc.h5ad"),author_function_sha256=digest(source),
        jar_sha256=digest(jar),num_cells=len(ids),undirected_edges=len(edges),seed=seed,tried=rows,
        membership_cells_compared=len(ids)*len(arrays),all_memberships_equal=True,
        selected_resolution=chosen,single_resolution_direct_clusters=direct,strict_boundary_rejected=True,
        above_boundary_accepted=True,invalid_grid_and_method_rejected=True,
        package_versions={n:importlib.metadata.version(n) for n in ["leidenalg","igraph","numpy","scipy","dask","h5py","scikit-learn"]}),indent=2))


if __name__=="__main__":
    main()
