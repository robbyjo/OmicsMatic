"""Verify the original Broad MATLAB .fig numerical q curves using the post-filter marker order.

Broad's published figure stores each value as log10(1-log10(q)). Two overdrawn series contain
identical markers and chromosome boundary points. Compare the inverse transform with the original
scores.gistic and the corresponding numeric table emitted by the native SVG command.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy.io import loadmat


def check(value, message):
    if not value:
        raise ValueError(message)


def published_curve(path, n):
    graph = loadmat(path, squeeze_me=True, struct_as_record=False)["hgS_070000"]
    series = []
    for axis in np.atleast_1d(graph.children):
        if axis.type == "axes":
            for child in np.atleast_1d(axis.children):
                if getattr(child,"type",None) == "graph2d.lineseries":
                    x,y=child.properties.XData,child.properties.YData
                    keep=(x==np.floor(x)) & (x>=1) & (x<=n)
                    if np.count_nonzero(keep)==n:
                        check(np.array_equal(x[keep],np.arange(1,n+1)), "Unrecognized source figure marker axis")
                        series.append(y[keep])
    check(len(series)==2 and np.array_equal(*series),"Expected two identical overdrawn marker tracks")
    return np.power(10.,series[0])-1.


def assay(source, capped, packaged):
    with h5py.File(capped) as f:
        cs=f["D/chrn"][0].astype(int)
        ps=f["D/pos"][0].astype(int)
    with (source/"scores.gistic").open() as f:
        fields=list(csv.DictReader(f,delimiter="\t"))
    if packaged:
        with (packaged/"scores.tsv").open() as f:
            observed=list(csv.DictReader(f,delimiter="\t"))
        check(len(observed)==len(fields),"Missing packaged score rows")
        for raw,native in zip(fields,observed):
            check(raw["Type"].upper()==native["direction"] and raw["Chromosome"].strip()==native["chromosome"] and int(raw["Start"])==int(native["start"]) and int(raw["End"])==int(native["end"]) and float(raw["-log10(q-value)"])==float(native["neg_log10_q"]),"Source/packaged plotted score mismatch")
    by_chr={chrom:(int(np.flatnonzero(cs==chrom)[0]), ps[cs==chrom]) for chrom in set(cs)}
    result={}
    for direction in ("amp","del"):
        fig=source/(direction+"_qplot.fig")
        q=published_curve(fig,len(cs))
        diff=np.full(len(cs),np.inf);starts=[]; interval_count=0; boundary_alternatives=0
        for r in fields:
            if r["Type"].lower()!=direction:continue
            chrom=int(r["Chromosome"]);base,pos=by_chr[chrom]
            l=base+np.searchsorted(pos,int(r["Start"]),"left")
            u=base+np.searchsorted(pos,int(r["End"]),"right")
            check(l<u,"No markers in original plotted interval")
            want=float(r["-log10(q-value)"])
            errors=np.abs(q[l:u]-want)
            # A repeated genomic position can represent more than one marker, with distinct q values.
            same_bp=ps[l:u]==ps[l]
            starts.append(float(np.min(errors[same_bp])))
            boundary_alternatives+=int(np.count_nonzero(np.isfinite(diff[l:u])))
            np.minimum(diff[l:u],errors,out=diff[l:u])
            interval_count+=1
        check(np.isfinite(diff).all(),"The released intervals leave uncovered markers")
        within=int(np.sum(diff<=0.50001e-6));start_match=int(np.sum(np.asarray(starts)<=0.50001e-6))
        check(start_match==interval_count,"Published plotted q values differ at represented interval starts")
        result[direction]=dict(interval_rows=interval_count,interval_start_q_matches=start_match,filtered_markers=len(cs),original_figure_q_matches=within,interior_markers_within_interval_vary=len(cs)-within,maximum_neg_log10_q_error=float(diff.max()),shared_boundary_marker_assignments=boundary_alternatives,original_matlab_figure_sha256=hashlib.sha256(fig.read_bytes()).hexdigest())
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ["snp6","lowpass","snp6-capped","lowpass-capped","out"]:p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--work",type=Path,help="Native result parent containing snp6-plot and lowpass-plot")
    p.add_argument("--jar",type=Path)
    a=p.parse_args()
    check((a.work is None)==(a.jar is None),"Specify producer JAR with the packaged plots")
    data=dict(status="PASS",source_version="Broad 2016_01_28",comparison_tolerance=0.50001e-6,interpretation="Compared full numerical q curves. The native SVG uses its own axes and layout. The Broad plots use an additional logarithmic display transform. An interval summarizes its first marker. Examine the original plot when an interior GeneGISTIC loss q value is required.")
    for name in ("snp6","lowpass"):
        data[name]=assay(getattr(a,name),getattr(a,name+"_capped"),a.work/(name+"-plot") if a.work else None)
    if a.jar:data["jar_sha256"]=hashlib.sha256(a.jar.read_bytes()).hexdigest()
    with a.out.open("x") as f:json.dump(data,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
