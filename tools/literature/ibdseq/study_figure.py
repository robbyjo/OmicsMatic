"""Recover the published P078 Supplementary Figures 16 and 17 from vector circles and their error bars."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import fitz

PDF_SHA="c2099178eba1002870df19d4e15e21ae0ddd4fb5710ae9de431fa6a3366dac34"
BINS=("5-6","6-8","8-12",">12")
COVERAGE=[("WGS",v) for v in ("2","1","0.75","0.5","0.25","0.1")]+[("1240k",v) for v in ("2","1","0.75","0.5")]
YREGIONS=[(83,212),(215,346),(350,480),(483,613)]

def midpoint(rect):
    return (rect.x0+rect.x1)/2,(rect.y0+rect.y1)/2

def calibrate(printed,ticks):
    # The drawn tick gives the coordinate, while the text identifies its numeric value.
    pairs=[]
    for position,value in printed:
        closest=min(ticks,key=lambda t:abs(position-t))
        assert abs(closest-position)<.3,(position,closest)
        pairs.append((closest,float(value)))
    pairs.sort()
    assert len(pairs)>=3 and all(pairs[i][0]<pairs[i+1][0] for i in range(len(pairs)-1))
    slope=(pairs[-1][1]-pairs[0][1])/(pairs[-1][0]-pairs[0][0])
    intercept=pairs[0][1]-slope*pairs[0][0]
    assert max(abs(slope*x+intercept-y) for x,y in pairs)<1e-5
    return slope,intercept

def read(pdf,figure):
    page=pdf[figure+11]
    assert f"Supplementary Fig.{figure}" in page.get_text()
    ds=page.get_drawings()
    def navy(d):
        return d.get("color") and max(d["color"][:2])<.01 and .49<d["color"][2]<.51
    circles={kind:[midpoint(d["rect"]) for d in ds if d["type"]==kind and len(d["items"])==8 and navy(d)] for kind in ("fs","s")}
    bars=[d["rect"] for d in ds if d["type"]=="s" and len(d["items"])==1 and navy(d)]
    assert len(bars)==200 and len(circles["fs"])==47 and len(circles["s"])==41
    ticks=[midpoint(d["rect"]) for d in ds if d["type"]=="fs" and d.get("fill")==(0,0,0) and len(d["items"])==1]
    words=[((w[0]+w[2])/2,(w[1]+w[3])/2,w[4]) for w in page.get_text("words") if w[4] in {f"{n/10:.1f}" for n in range(1,11)}]
    xcal=[]
    for low,high in ((191,321),(322,449)):
        labels=[(x,v) for x,y,v in words if low<x<high and 617<y<620]
        assert len(labels)==4
        xcal.append(calibrate(labels,[x for x,y in ticks if low<x<high and 614<y<615]))
    ycal=[]
    for low,high in YREGIONS:
        ycal.append(calibrate([(y,v) for x,y,v in words if 174<x<190 and low<y<high],
                              [y for x,y in ticks if 190<x<191 and low<y<high]))
    labels=("ancIBD","IBDseq") if figure==16 else ("IBDseq","IBDseq-transversion")
    occupied={kind:set() for kind in circles}
    result=[]
    for i in range(40):
        b,slot=divmod(i,10)
        a,shift=xcal[0 if slot<6 else 1]
        c,off=ycal[b]
        for kind,offset,label in zip(("fs","s"),(1,3),labels):
            horizontal,vertical=bars[5*i+offset:5*i+offset+2]
            assert horizontal.height<.001 and vertical.width<.001
            center=(vertical.x0,horizontal.y0)
            j=min((k for k in range(len(circles[kind])) if k not in occupied[kind]),key=lambda j:math.dist(center,circles[kind][j]))
            assert math.dist(center,circles[kind][j])<.001, (figure,i,kind,center,circles[kind][j])
            occupied[kind].add(j)
            x,y=circles[kind][j]
            rec=dict(figure=figure,caller=label,assay=COVERAGE[slot][0],coverage=COVERAGE[slot][1],bin_cm=BINS[b],
                     mean_precision=y*c+off,mean_recall=x*a+shift,
                     se_precision=abs(c)*vertical.height/2,se_recall=abs(a)*horizontal.width/2)
            assert all(-1e-5<=rec[k]<=1.00001 for k in ("mean_precision","mean_recall"))
            result.append(rec)
    return result

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf",type=Path,required=True)
    p.add_argument("--ed2-statistics",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    assert hashlib.sha256(a.pdf.read_bytes()).hexdigest()==PDF_SHA
    a.out.mkdir(exist_ok=True)
    with fitz.open(a.pdf) as doc:rows=read(doc,16)+read(doc,17)
    def key(r):return (r["assay"],r["coverage"],r["bin_cm"])
    allsite16={key(r):r for r in rows if r["caller"]=="IBDseq" and r["figure"]==16}
    allsite17={key(r):r for r in rows if r["caller"]=="IBDseq" and r["figure"]==17}
    assert len(allsite16)==len(allsite17)==40
    errors={f:max(abs(r[f]-allsite17[k][f]) for k,r in allsite16.items()) for f in ("mean_precision","mean_recall","se_precision","se_recall")}
    with a.ed2_statistics.open() as reader:
        stats=list(csv.DictReader(reader,delimiter="\t"))
    index={(r["technology"].lower(),float(r["depth"]),r["bin_cm"],r["metric"]):r for r in stats if r["caller"]=="ancIBD"}
    independent={}
    for measure in ("precision","recall"):
        for attr,field in (("mean","mean"),("se","standard_error")):
            deltas=[]
            for r in rows:
                if r["caller"]!="ancIBD":continue
                v=index[(r["assay"].lower(),float(r["coverage"]),r["bin_cm"].replace(">12","12-inf"),measure)]
                deltas.append(abs(r[attr+"_"+measure]-float(v[field])))
            independent[attr+"_"+measure]=max(deltas)
    assert max(independent.values())<1e-5,independent
    assert max(errors.values())<1e-5,errors
    with (a.out/"STUDY-FIGURES.tsv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n");w.writeheader()
        for r in rows:w.writerow({k:(f"{v:.8f}" if isinstance(v,float) else v) for k,v in r.items()})
    report=dict(status="PASS",source_pdf_sha256=PDF_SHA,vector_rows=len(rows),se_coordinates=len(rows)*2,
                means_per_population=40,source_reported_replicates_per_condition=50,independent_ED2_ancIBD_error=independent,
                unfiltered_IBDseq_cross_figure_error=errors,
                interpretation="Means and SEM read at PDF plotting precision. The two figures repeat 40 unfiltered IBDseq cases; 40 transversion cases are distinct. No individual IBDseq benchmark replicate values are recoverable from these plotted aggregates.")
    (a.out/"STUDY-FIGURES.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":main()
