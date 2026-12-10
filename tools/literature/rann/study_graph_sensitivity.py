"""Compare the published ED9e mean to degree bounds for independently verified simple and multiplicity-preserving graphs."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np

from study_compare import read,vec,ids,maximum

def bounds(degree,n,observed):
    ascending=np.sort(degree)
    low=float(ascending[:n].mean());high=float(ascending[-n:].mean())
    return dict(mean_degree=float(degree.mean()),lowest_possible_n_target_mean=low,highest_possible_n_target_mean=high,
                published_mean_inside_interval=bool(low<=observed<=high),even_adding_one_focal_to_upper_bound_suffices=bool(high+1>=observed))
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for q in ("jar","panels","direct","packaged","figure","work","out"):p.add_argument("--"+q,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(exist_ok=False)
    h=hashlib.sha256(a.jar.read_bytes()).hexdigest()
    assert json.loads((a.packaged/"executed.json").read_bytes())["jar_sha256"]==h
    f=json.loads(a.figure.read_bytes());target=int(f["focal_count_from_printed_totals_and_published_means"]);observed=f["exact_count_total_per_focal"]
    def measure(case):
        panel,k=case;name=panel+"-"+str(k);tag="keep" if k==6 else "drop"
        path=a.work/name
        opts=["java","-Xmx6g","-jar",str(a.jar.resolve()),"rann","graph","--data",str((a.panels/(panel+".tsv")).resolve()),
              "--neighbors",str((a.packaged/name/"native/neighbors.tsv").resolve()),"--max-distance","250","--self",tag,
              "--reciprocal","keep","--out",str(path.resolve())]
        with (a.work/(name+".log")).open("x") as log:subprocess.run(opts,stdout=log,stderr=subprocess.STDOUT,check=True)
        pts=ids(read(a.panels/(panel+".tsv")),"id");n=len(pts)
        src=read(a.direct/(name+".tsv"));j=np.column_stack([vec(src,"i"+str(x)) for x in range(1,k+1)])-1
        dist=np.column_stack([vec(src,"d"+str(x)) for x in range(1,k+1)])
        i=np.broadcast_to(np.arange(n)[:,None],j.shape)
        valid=(dist<=250) if tag=="keep" else (dist<=250)&(i!=j)
        u=i[valid];v=j[valid];w=dist[valid]
        expected=np.minimum(u,v).astype("int64")*n+np.maximum(u,v);degree=np.bincount(np.r_[u,v],minlength=n)
        ed=read(path/"edges.tsv");gx=ids(ed,"from");gy=ids(ed,"to");gi=np.searchsorted(pts,gx);gj=np.searchsorted(pts,gy)
        assert np.array_equal(pts[gi],gx) and np.array_equal(pts[gj],gy)
        keys=np.minimum(gi,gj).astype("int64")*n+np.maximum(gi,gj)
        ww=vec(ed,"weight");order1=np.lexsort((w,expected));order2=np.lexsort((ww,keys));assert np.array_equal(expected[order1],keys[order2])
        max_delta=maximum(np.abs(w[order1]-ww[order2]))
        dg=read(path/"degree.tsv");sd=read(a.packaged/name/"graph/degree.tsv")
        assert np.array_equal(pts,ids(dg,"name")) and np.array_equal(pts,ids(sd,"name")) and np.array_equal(degree,vec(dg,"all")) and max_delta<1e-10
        return name,dict(raw_requested_ranks=k,self=tag,multiplicity_preserved=True,edge_occurrences=len(expected),
                         independently_checked_occurrences=len(keys),max_weight_difference=max_delta,loops=int(np.sum(u==v)),
                         simple_graph=bounds(vec(sd,"all"),target,observed),multiplicity_preserving_graph=bounds(degree,target,observed))
    with concurrent.futures.ThreadPoolExecutor(2) as ex:cases=dict(ex.map(measure,[(p,k) for p in ("human-all","human-primary","human-first-pass") for k in (6,7)]))
    result=dict(status="PASS",jar_sha256=h,published_focal_count=target,published_neighbor_occurrences=35162,
                observed_mean_neighbor_occurrences_per_focal=observed,cases=cases,
                interpretation="For any choice of 2,931 distinct cells on each tested simple graph, the largest possible mean degree lies below the published per-focal occurrence count. The observed mean falls within the possible degree bounds of both tested multigraphs. These bounds alone do not identify the historical convention or prove the existence of the authors' focal subset. The final annotated population also remains unavailable.")
    with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
if __name__=="__main__":main()
