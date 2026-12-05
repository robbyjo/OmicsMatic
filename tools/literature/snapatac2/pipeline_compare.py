"""Compare normal CLI output to independently called SnapATAC2 2.4.0 on public PBMC inputs."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import snapatac2 as snap
from sklearn.metrics import adjusted_rand_score, silhouette_score


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(4<<20),b""): h.update(b)
    return h.hexdigest()


def invoke(jar, work, op, opts):
    out=work/op
    cmd=["java","-jar",str(jar),"snapatac2",op,"--version","2.4.0","--python",sys.executable,
         "--out",str(out),*map(str,opts)]
    with (work/(op+".log")).open("wb") as f:
        subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
    return out/"results"


def maxdiff(a,b):
    x=(a-b).tocsr()
    return float(abs(x.data).max(initial=0))


def compare(jar,bam,qc,control,work):
    work.mkdir()
    fragment_args=["--bam",bam,"--barcode-tag","CB"]
    f=invoke(jar,work,"fragments",fragment_args)
    expected=work/"direct-fragments.tsv.gz"
    stats=snap.pp.make_fragment_file(bam,expected,is_paired=True,barcode_tag="CB",min_mapq=30,
                                     shift_left=4,shift_right=-5,chunk_size=50000000)
    with gzip.open(expected,"rt") as a,gzip.open(f/"fragments.tsv.gz","rt") as b:
        rows=sorted(a); assert rows==sorted(b) and len(rows)==108
    assert (f/"alignment-statistics.txt").read_text()==str(stats)+"\n"

    gene_args=["--input",qc,"--annotation",control/"genes.gff3"]
    g=invoke(jar,work,"gene-activity",gene_args)
    raw=snap.read(qc,backed="r")
    ref=snap.pp.make_gene_matrix(raw,control/"genes.gff3",file=work/"direct-genes.h5ad",use_x=False,id_type="gene")
    got=snap.read(g/"activity.h5ad",backed="r")
    assert list(ref.obs_names)==list(got.obs_names)==list(raw.obs_names)
    assert list(ref.var_names)==list(got.var_names)
    gx=got.X[:]
    gene_error=maxdiff(ref.X[:],gx)
    assert gene_error==0 and gx.nnz>0
    gene=dict(cells=got.n_obs,genes=got.n_vars,nonzero=gx.nnz,maximum_count_error=gene_error)
    got.close();ref.close();raw.close()

    cluster_args=["--input",qc,"--blacklist",control/"blacklist.bed","--chromosomes","chr1",
                  "--components","8","--neighbors","12","--min-cluster-size","5","--resolutions","0.2,0.8"]
    c=invoke(jar,work,"cluster",cluster_args)
    shutil.copyfile(qc,work/"direct-graph.h5ad")
    ref=snap.read(work/"direct-graph.h5ad",backed="r+")
    got=snap.read(c/"cluster.h5ad",backed="r")
    excluded=[name for name in ref.uns["reference_sequences"]["reference_seq_name"] if name!="chr1"]
    snap.pp.add_tile_matrix(ref,bin_size=500,exclude_chroms=excluded,inplace=True)
    snap.pp.select_features(ref,n_features=99999999,filter_lower_quantile=.005,filter_upper_quantile=.005,
                            max_iter=1,blacklist=control/"blacklist.bed",inplace=True)
    assert list(ref.obs_names)==list(got.obs_names) and list(ref.var_names)==list(got.var_names)
    assert maxdiff(ref.X[:],got.X[:])==0 and np.array_equal(ref.var["selected"].to_numpy(),got.var["selected"].to_numpy())
    snap.tl.spectral(ref,n_comps=8,random_state=0,sample_size=None,distance_metric="cosine",weighted_by_sd=True)
    a,b=ref.obsm["X_spectral"],got.obsm["X_spectral"]
    assert a.shape==b.shape
    embedding_error=float(np.max(abs(a@a.T-b@b.T)))
    assert embedding_error<1e-8
    snap.pp.knn(ref,n_neighbors=12,use_rep="X_spectral",method="exact",n_jobs=1,random_state=0)
    ga,gb=(o.obsp["distances"].tocsr() for o in (ref,got))
    assert np.array_equal(ga.indptr,gb.indptr) and np.array_equal(ga.indices,gb.indices)
    distance_error=maxdiff(ga,gb)
    assert distance_error<1e-8
    with (c/"resolutions.tsv").open() as f: evaluations=list(csv.DictReader(f,delimiter="\t"))
    with (c/"clusters.tsv").open() as f: assigned=list(csv.DictReader(f,delimiter="\t"))
    assert [r["barcode"] for r in assigned]==list(ref.obs_names)
    resolutions=[]
    for rec,res in zip(evaluations,[0.2,0.8],strict=True):
        labels=np.array(snap.tl.leiden(ref,resolution=res,objective_function="modularity",min_cluster_size=5,
                            random_state=0,weighted=True,use_leidenalg=False,inplace=False),dtype=str)
        output=np.array([v["leiden_"+str(res)] for v in assigned])
        assert list(got.obs["leiden_"+str(res)])==list(output)
        assert np.array_equal(labels=="-1",output=="-1") and adjusted_rand_score(labels,output)==1
        used=labels!="-1"
        delta=abs(float(rec["silhouette"])-silhouette_score(a[used],labels[used]))
        assert delta<1e-8
        resolutions.append(dict(resolution=res,adjusted_rand=1,silhouette_difference=delta,clusters=int(rec["clusters"])))
    graph=dict(cells=ref.n_obs,tiles=ref.n_vars,selected=int(np.sum(ref.var["selected"].to_numpy())),
               edges=ga.nnz,weighted_dimensions=a.shape[1],requested_dimensions=8,
               maximum_spectral_gram_error=embedding_error,maximum_graph_distance_error=distance_error,resolutions=resolutions)
    got.close();ref.close()
    return dict(status="passed",version=snap.__version__,jar_sha256=digest(jar),input_bam_sha256=digest(bam),
                fragments_rows_compared=len(rows),fragment_statistics_equal=True,gene_activity=gene,cluster=graph)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","bam","qc","control","work","receipt"): parser.add_argument(name,type=Path)
    args=parser.parse_args()
    assert snap.__version__=="2.4.0"
    result=compare(*(p.resolve() for p in (args.jar,args.bam,args.qc,args.control,args.work)))
    args.receipt.write_text(json.dumps(result,indent=2)+"\n")
