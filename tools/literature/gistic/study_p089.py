"""Check the P089 lymphoma source score tables against the vector paths in the published figure."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import fitz
import numpy as np
import openpyxl

HEADER=("Type","Chromosome","Position","Position_offset","qvalue(-log10)","G-score","average_amplitude","frequency")
COLORS={"Amp":(.698,.094,.169),"Del":(.129,.400,.675),"ruler":(.791,.791,.791)}


def color(row):
    return tuple(round(x,3) for x in row["color"] or [])


def profile_distance(points,segments):
    """Minimum distance to a complete path, using nearest vertical bands for pruning."""
    a,b=segments[:,0],segments[:,1]
    bot=np.minimum(a[:,1],b[:,1]);top=np.maximum(a[:,1],b[:,1])
    result=[]
    for point in points:
        vertical=np.maximum(np.maximum(bot-point[1],point[1]-top),0)
        near=vertical<=max(.2,float(vertical.min())+.02)
        def closest(mask):
            side=b[mask]-a[mask];off=point-a[mask]
            divisor=np.einsum("ij,ij->i",side,side)
            fraction=np.clip(np.einsum("ij,ij->i",off,side)/np.where(divisor==0,1,divisor),0,1)
            return float(np.linalg.norm(off-fraction[:,None]*side,axis=1).min())
        dist=closest(near)
        if dist>.2 and np.any((vertical<=dist)&~near):dist=closest(vertical<=dist)
        result.append(dist)
    return np.array(result)


def stat(values):
    return {"vertices":len(values),"within_0_02_point":int((values<=.02).sum()),
            "within_0_20_point":int((values<=.20).sum()),"median_error_points":float(np.median(values)),
            "p95_error_points":float(np.percentile(values,95)),"maximum_error_points":float(values.max())}


def panel(shapes,rows,name,kind):
    left=name=="Fig. 3a";amp=kind=="Amp"
    # Independent panel rectangles in the publisher's page-five PDF coordinate system.
    xlo,xhi=((185,246) if amp else (117,177)) if left else ((377,438) if amp else (308,368))
    baseline=228.075 if left else 229.90
    grid=[r["rect"] for r in shapes if color(r)==COLORS["ruler"] and xlo<r["rect"].x0<r["rect"].x1<xhi
          and 66<r["rect"].y0<231 and r["rect"].height<.01]
    ticks=[r["rect"].x0 for r in shapes if color(r)==(0,0,0) and xlo<r["rect"].x0<xhi
           and abs(r["rect"].y0-baseline)<.12 and 1.8<r["rect"].height<2.1 and r["rect"].width<.002]
    ticks=sorted(ticks,reverse=not amp)
    assert len(grid)==22 and len(ticks)==5,(len(grid),len(ticks))
    chr_ends=sorted(r[3] for r in rows if r[0]=="Chr")
    yy=np.array(sorted(r.y0 for r in grid));xs,x0=np.polyfit(np.arange(5)*2,ticks,1)
    ys,y0=np.polyfit(chr_ends,yy,1)
    sample=[r for r in rows if r[0]==kind]
    assert len(sample)%2==0
    assert all(a[:2]+a[4:]==b[:2]+b[4:] for a,b in zip(sample[::2],sample[1::2]))
    assert all(r[3]>=l[3] for l,r in zip(sample,sample[1:]))
    points=np.array([(x0+xs*r[4],y0+ys*r[3]) for r in sample])
    green=[r["rect"].x0 for r in shapes if color(r)==(.102,.596,.314) and xlo<r["rect"].x0<xhi
           and r["rect"].width<.002 and 155<r["rect"].height<170 and r["rect"].y1<231]
    if len(green)!=1 or abs(green[0]-(x0+2*xs))>.005:
        raise ValueError("Green significance line does not match the calibrated q=0.01 position.")
    paths=[]
    for shape in shapes:
        box=shape["rect"]
        if color(shape)!=COLORS[kind] or not 66<box.y0<=box.y1<231:continue
        if (box.x0>265)==left:continue
        assert all(item[0]=="l" for item in shape["items"])
        paths.extend([[list(item[1]),list(item[2])] for item in shape["items"]])
    segments=np.array(paths);assert len(segments)>0
    verts=np.unique(segments.reshape(-1,2),axis=0)
    published_distance=profile_distance(points,segments)
    input_lines=np.stack([points[:-1],points[1:]],axis=1)
    reverse_distance=profile_distance(verts,input_lines)
    significant=10**-2
    offscale=np.array([r[4]>8 for r in sample])
    offsets={r[1]:r[3]-r[2] for r in sample};assert all(offsets[r[1]]==r[3]-r[2] for r in sample)
    freq=sorted({r[7] for r in sample});denom=9 if left else 8
    assert all(abs(x*denom-round(x*denom))<.00001 for x in freq)
    return {"source_points":len(points),"endpoint_pairs":len(points)//2,"source_frequency_grid_denominator":denom,
            "observed_score_maxima":{"minus_log10_q":max(r[4] for r in sample),"G_score":max(r[5] for r in sample)},
            "source_intervals_q_below_0_01":int(sum(r[4]>-np.log10(significant) for r in sample[::2])),
            "q_unit_points":float(xs),"bp_unit_points":float(ys),"zero_x":float(x0),"zero_y":float(y0),
            "chromosome_tick_max_error_points":float(np.max(np.abs(yy-(ys*np.array(chr_ends)+y0)))),
            "q_tick_max_error_points":float(np.max(np.abs(np.array(ticks)-(xs*np.arange(5)*2+x0)))),
            "published_line_segments":len(segments),"source_points_outside_printed_q_tick_extent":sum(r[4]>8 for r in sample),
            "green_line_q_value":significant,"green_line_calibration_error_points":float(abs(green[0]-(x0+2*xs))),
            "source_vertices_in_printed_extent":stat(published_distance[~offscale]),
            "outside_extent_and_outside_tolerance":int((offscale & (published_distance>.02)).sum()),
            "source_vertices_to_figure":stat(published_distance),"figure_vertices_to_source":stat(reverse_distance)}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("source_workbook",type=Path)
    p.add_argument("paper_pdf",type=Path);p.add_argument("out",type=Path);a=p.parse_args();a.out.mkdir()
    w=openpyxl.load_workbook(a.source_workbook,read_only=True,data_only=True)
    doc=fitz.open(a.paper_pdf);pg=doc[4];drawings=pg.get_drawings()
    report={"pdf_sha256":hashlib.sha256(a.paper_pdf.read_bytes()).hexdigest(),
            "workbook_sha256":hashlib.sha256(a.source_workbook.read_bytes()).hexdigest(),"panels":{}}
    for name,group in (("Fig. 3a","FL"),("Fig. 3b","DHL")):
        it=iter(w[name].values);assert next(it)==HEADER
        rows=[r for r in it if any(x is not None for x in r)]
        with (a.out/(group+".tsv")).open("x",newline="",encoding="utf-8") as out:
            wr=csv.writer(out,delimiter="\t",lineterminator="\n");wr.writerow(HEADER);wr.writerows(rows)
        report["panels"][group]={"source_rows":len(rows),"source_types":dict(Counter(r[0] for r in rows)),
                                 "curve_comparisons":{label:panel(drawings,rows,name,label) for label in ("Amp","Del")}}
    (a.out/"figure.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
