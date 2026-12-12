"""Recover Fig. 2b mouse medians and fitted lines from the public P009 PDF at plot precision."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pymupdf


PDF_SHA = "347ce37a37d83ce00919c038b6e6b66c1fb834569a9364051454d16d0d71c48a"
AGES_H5_SHA = "1c0e61c35764922b167f4674bb68e01dc8705790ec22387c3607c2132d0d0e37"


def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda:stream.read(1<<20), b""):
            h.update(block)
        return h.hexdigest()


def arc_center(item):
    p = np.array([tuple(v) for v in item[1:]])
    # Three points on a PDF cubic Bezier boundary approximate a circular arc.
    a = p[0]
    b = (p[0]+3*p[1]+3*p[2]+p[3])/8
    c = p[3]
    ab, ac = b-a, c-a
    chord = np.linalg.norm(ac)
    if chord < .25 or abs(np.linalg.det([ab,ac])) < 1e-4:
        return None
    center = a + np.linalg.solve(2*np.array([ab,ac]), [ab@ab,ac@ac])
    return (*center, np.linalg.norm(a-center), chord)


def axes(paths, words, i):
    box=paths[i+1]["rect"]
    ticks=paths[i-1]["items"]
    def x_ticks(items):
        return [e[1].x for e in items if e[0]=="l" and abs(e[2].x-e[1].x)<.01]
    xt=x_ticks(ticks) or x_ticks(paths[i-3]["items"])
    if len(xt)!=3:
        raise ValueError("Expected x-axis ticks at 10, 20 and 30 months")
    xstep=(xt[2]-xt[0])/20
    xzero=xt[0]-10*xstep
    yt=[]
    for e in ticks:
        if e[0]!="l" or e[1].x==e[2].x:
            continue
        y=e[1].y
        matches=[w[4].replace("−","-") for w in words if box.x0-17<w[0]<box.x0
                 and abs((w[1]+w[3])/2-y)<.7 and w[4].replace("−","-").lstrip("-").isdigit()]
        if len(matches)==1:
            yt.append((y,int(matches[0])))
    if len(yt)<2:
        raise ValueError("Insufficient tick labels for predicted-age axis")
    pixel,age=np.array(yt).T
    ystep,yzero=np.polyfit(pixel,age,1)
    name=" ".join(w[4] for w in words if abs((w[0]+w[2]-box.x0-box.x1)/2)<22
                  and abs(w[1]+8-box.y0)<2)
    lower_r=[w for w in words if w[4]=="r" and box.x0<w[0]<box.x1 and box.y0<w[1]<box.y1]
    if len(lower_r)!=1:
        raise ValueError("Could not identify printed median correlation for "+name)
    label=lower_r[0]
    numbers=[w[4] for w in words if label[0]<w[0]<label[0]+14 and abs(w[1]-label[1])<.9
             and w[4].replace(".","",1).isdigit()]
    if len(numbers)!=1:
        raise ValueError("Ambiguous coefficient label for "+name)
    return box,xzero,xstep,yzero,ystep,name,float(numbers[0])


def extract(args):
    if digest(args.pdf)!=PDF_SHA or digest(args.ages_h5)!=AGES_H5_SHA:
        raise ValueError("Supply the generation-pinned article PDF and public coronal T-cell age reference")
    with h5py.File(args.ages_h5) as h5:
        ages=np.unique(h5["age"][:]).astype(float)
    if len(ages)!=20:raise ValueError("Expected the 20 deposited mouse ages")
    with pymupdf.open(args.pdf) as pdf:
        page=pdf[3]
        paths,words=page.get_drawings(),page.get_text("words")
    args.out.mkdir(parents=True,exist_ok=False)
    panels={}
    details=[]
    for i,q in enumerate(paths):
        if not (q["type"]=="s" and len(q["items"])==99 and 170<q["rect"].y0<270):
            continue
        box,xzero,xstep,yzero,ystep,name,printed=axes(paths,words,i)
        arcs=[]
        for path in paths[max(0,i-400):i-1]:
            r=path["rect"]
            if not(path["type"].startswith("f") and r.x0>=box.x0-.02 and r.x1<=box.x1+.02
                   and r.y0>=box.y0-.02 and r.y1<=box.y1+.02):
                continue
            for e in path["items"]:
                if e[0]!="c":continue
                arc=arc_center(e)
                if arc is not None and min(abs(arc[2]-.892),abs(arc[2]-1.248))<.025 and arc[3]>.43:
                    arcs.append(arc)
        medians=[]
        for age in ages:
            predicted_x=xzero+xstep*age
            coords=[arc[1] for arc in arcs if abs(arc[0]-predicted_x)<.07]
            if len(coords)<4:raise ValueError(f"Missing circular marker for {name} at {age}")
            center=np.median(coords)
            median=yzero+ystep*center
            medians.append(median)
            details.append((name,age,median,len(coords),max(abs(np.array(coords)-center))))
        slope,intercept=np.polyfit(ages,medians,1)
        line=np.array([tuple(z[1]) for z in q["items"]]+[tuple(q["items"][-1][2])])
        line_slope,line_intercept=np.polyfit((line[:,0]-xzero)/xstep,yzero+ystep*line[:,1],1)
        r=float(np.corrcoef(ages,medians)[0,1])
        panels[name]=dict(ages=len(ages),printed_r=printed,marker_r=r,agrees_at_figure_precision=round(r,2)==printed,
                          marker_slope=slope,marker_intercept=intercept,line_slope=line_slope,line_intercept=line_intercept,
                          slope_difference=abs(slope-line_slope),intercept_difference_months=abs(intercept-line_intercept))
    if len(panels)!=18 or len(details)!=360 or not all(v["agrees_at_figure_precision"] for v in panels.values()):
        raise ValueError("Printed figure and extracted medians disagree")
    for file,header,values in [
        ("points.tsv",["series","x","y"],[row[:3] for row in details]),
        ("marker-audit.tsv",["series","age","median_prediction","eligible_arcs","max_y_center_deviation_points"],details)]:
        with (args.out/file).open("x",newline="") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(header);writer.writerows(values)
    report=dict(status="PASS",figure="Fig. 2b",source_pdf_sha256=PDF_SHA,mouse_age_input_sha256=AGES_H5_SHA,
                extraction_versions=dict(pymupdf=pymupdf.VersionBind,numpy=np.__version__,h5py=h5py.__version__),
                cell_types=len(panels),mice=len(ages),age_medians=len(details),minimum_arc_estimates=min(r[3] for r in details),
                maximum_vector_center_deviation_points=max(r[4] for r in details),
                maximum_slope_difference=max(v["slope_difference"] for v in panels.values()),
                maximum_intercept_difference_months=max(v["intercept_difference_months"] for v in panels.values()),
                printed_correlations_matched=sum(v["agrees_at_figure_precision"] for v in panels.values()),
                points_sha256=digest(args.out/"points.tsv"),detail_sha256=digest(args.out/"marker-audit.tsv"),panels=panels)
    (args.out/"figure.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf",type=Path,required=True)
    parser.add_argument("--ages-h5",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    extract(parser.parse_args())
