"""Check every RANN neighbor rank, distance and undirected edge against the exact original package."""
import argparse
import json
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as csv

PANELS=("human-all","human-primary","human-first-pass","mouse-healthy")
def read(p):
    return csv.read_csv(p,parse_options=csv.ParseOptions(delimiter="\t"))
def vec(t,c):
    return t[c].to_numpy()
def ids(t,c):
    return pc.cast(pc.utf8_slice_codeunits(t[c],start=1),pa.int64()).to_numpy()
def maximum(x):
    return float(np.max(x)) if np.size(x) else 0.0

def neighbor_check(path,expected_i,expected_d,labels,xy):
    t=read(path);n,k=expected_i.shape
    if t.column_names!=["query_id","rank","index","neighbor_id","distance"]:raise ValueError("Changed neighbor schema")
    q=ids(t,"query_id").reshape(n,k);rank=vec(t,"rank").reshape(n,k);idx=vec(t,"index").reshape(n,k)-1
    if np.any((idx<0)|(idx>=n)):raise ValueError("Out-of-range neighbor index")
    named=ids(t,"neighbor_id").reshape(n,k)
    if not np.all(q==labels[:,None]) or not np.all(rank==np.arange(1,k+1)) or not np.all(named==labels[idx]):
        raise ValueError("Neighbor row order, index or id mismatch")
    d=vec(t,"distance").reshape(n,k)
    if not np.isfinite(d).all():raise ValueError("Nonfinite neighbor distance")
    coord=xy[idx]-xy[:,None,:];euclidean=np.hypot(coord[:,:,0],coord[:,:,1])
    differences=np.abs(d-expected_d);wrong=idx!=expected_i
    return dict(rows=n*k,ordered_index_mismatches=int(wrong.sum()),equal_distance_alternatives=int(np.count_nonzero(wrong & (differences<=1e-10))),
                out_of_tolerance_distance_entries=int(np.count_nonzero(differences>1e-10)),max_abs_distance_from_original=maximum(differences),
                max_abs_distance_from_direct_geometry=maximum(np.abs(d-euclidean)))

def checkpoint(xy,expected):
    n,k=expected.shape
    subset=np.unique(np.linspace(0,n-1,num=min(n,128),dtype=np.int64));largest=0.
    for s in subset:
        dx=xy-xy[s];dist=np.hypot(dx[:,0],dx[:,1]);ordered=np.sort(np.partition(dist,k-1)[:k])
        largest=max(largest,maximum(np.abs(ordered-expected[s])))
    return dict(queries=len(subset),distances_evaluated=int(len(subset)*n),ordered_neighbor_distances=len(subset)*k,max_abs_difference=largest)

def graph_certificate(root,n,k,ref_idx,dist,labels):
    i=np.broadcast_to(np.arange(n)[:,None],(n,k));j=ref_idx;selfhit=i==j;close=dist<=250
    take=(~selfhit)&close;a=i[take];b=j[take];weights=dist[take]
    undirected=np.minimum(a,b).astype("int64")*n+np.maximum(a,b)
    orig,ix,freq=np.unique(undirected,return_index=True,return_counts=True);orig_weights=weights[ix]
    degree=np.bincount(np.r_[orig//n,orig%n],minlength=n)
    verts=read(root/"vertices.tsv");deg=read(root/"degree.tsv");edges=read(root/"edges.tsv")
    if not np.array_equal(ids(verts,"name"),labels) or not np.array_equal(ids(deg,"name"),labels):
        raise ValueError("Vertex membership or order differs")
    u=ids(edges,"from");v=ids(edges,"to");ea=np.searchsorted(labels,u);eb=np.searchsorted(labels,v)
    if (ea>=n).any() or (eb>=n).any() or not np.array_equal(labels[ea],u) or not np.array_equal(labels[eb],v):
        raise ValueError("Unrecognized edge endpoint")
    found=np.minimum(ea,eb).astype("int64")*n+np.maximum(ea,eb)
    keys,order,occurs=np.unique(found,return_index=True,return_counts=True)
    common,ia,ib=np.intersect1d(orig,keys,assume_unique=True,return_indices=True)
    err=maximum(abs(orig_weights[ia]-vec(edges,"weight")[order[ib]]))
    return dict(original_vertices=n,original_directed_ranks=int(n*k),self_hits=int(selfhit.sum()),
                distance_exceeds_250=int(np.count_nonzero(~close)),distance_exactly_250=int(np.count_nonzero(dist==250)),retained_nonself_directions=len(a),
                original_unique_undirected_edges=len(orig),reciprocal_pairs=int(np.count_nonzero(freq==2)),original_isolates=int(np.count_nonzero(degree==0)),
                original_degree_min=int(degree.min()),original_degree_max=int(degree.max()),packaged_undirected_edges=edges.num_rows,
                duplicate_output_edges=int(np.sum(occurs-1)),missing_original_edges=int(len(orig)-len(common)),unexpected_edges=int(len(keys)-len(common)),
                degree_mismatches=int(np.count_nonzero(degree!=vec(deg,"all"))),max_abs_weight_difference=err)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for a in ("panels","packaged","direct","out"):p.add_argument("--"+a,type=Path,required=True)
    a=p.parse_args();execution=json.loads((a.packaged/"executed.json").read_bytes());cases={};ok=True
    for panel in PANELS:
        points=read(a.panels/(panel+".tsv"));labels=ids(points,"id")
        if not np.all(np.diff(labels)>0):raise ValueError("Source row mapping changed")
        xy=np.column_stack([vec(points,"x"),vec(points,"y")]);n=points.num_rows
        for k in (6,7):
            case=panel+"-"+str(k);rd=read(a.direct/(case+".tsv"))
            if not np.array_equal(vec(rd,"query"),np.arange(1,n+1)):raise ValueError("Direct R output reordered")
            idx=np.column_stack([vec(rd,"i"+str(i)) for i in range(1,k+1)])-1
            d=np.column_stack([vec(rd,"d"+str(i)) for i in range(1,k+1)]);root=a.packaged/case
            nn={e:neighbor_check(root/e/"neighbors.tsv",idx,d,labels,xy) for e in ("native","original")}
            brute=checkpoint(xy,d);graph=graph_certificate(root/"graph",n,k,idx,d,labels)
            passed=(all(v["ordered_index_mismatches"]==v["out_of_tolerance_distance_entries"]==0 and
                        v["max_abs_distance_from_direct_geometry"]<=1e-10 for v in nn.values()) and brute["max_abs_difference"]<=1e-10 and
                    all(graph[q]==0 for q in ("missing_original_edges","unexpected_edges","duplicate_output_edges","degree_mismatches")) and
                    graph["max_abs_weight_difference"]<=1e-10)
            cases[case]=dict(passed=bool(passed),neighbors=nn,independent_bruteforce=brute,graph=graph)
            ok=ok and passed
    res=dict(status="PASS" if ok else "MISMATCH",jar_sha256=execution["jar_sha256"],rann_version="2.6.2",
             scope="Study-coordinate reconstructions and a partial first-pass subset; final clinical annotations and graph edges were not supplied.",
             maximum_distance_inclusive=250,coordinate_unit="full-resolution image pixels",self="drop identity self",reciprocal="collapse",cases=cases)
    with a.out.open("x") as out:json.dump(res,out,indent=2);out.write("\n")
    if not ok:raise SystemExit("Measured discrepancies retained in the result.")
if __name__=="__main__":main()
