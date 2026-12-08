"""Recover the seven mouse calibration panels of published Nature Methods Figure 2f."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import fitz
import numpy as np

PANELS={0:"mouse hippocampus seqFISH",1:"mouse VISp MERFISH",2:"mouse primary cortex STARmap",
        4:"mouse VISp ISS",6:"mouse somatosensory cortex osmFISH",7:"mouse VISp ExSeq",
        8:"mouse gastrulation seqFISH"}
METHODS=["Harmony","SpaGE","Tangram"]


def inspect(pdf):
    doc=fitz.open(pdf);page=doc[3]; paths=page.get_drawings()
    boxes=sorted((p["rect"] for p in paths if p["type"]=="f" and 36<p["rect"].width<39 and 56<p["rect"].height<59 and 370<p["rect"].y0<373),key=lambda r:r.x0)
    assert len(boxes)==11
    lines=[("".join(s["text"] for s in l["spans"]),l["bbox"]) for b in page.get_text("dict")["blocks"] if "lines" in b for l in b["lines"]]
    result={}
    for index,name in PANELS.items():
        b=boxes[index]
        x_ticks=sorted(p["rect"].x0 for p in paths if p["type"]=="s" and p["rect"].width<0.015 and 0.8<p["rect"].height<1.3 and abs(p["rect"].y0-b.y1)<0.02 and b.x0<p["rect"].x0<b.x1)
        y_ticks=sorted((p["rect"].y0 for p in paths if p["type"]=="s" and p["rect"].height<0.015 and 0.8<p["rect"].width<1.3 and abs(p["rect"].x1-b.x0)<0.02 and b.y0<p["rect"].y0<b.y1),reverse=True)
        assert len(x_ticks)==3 and len(y_ticks)==6
        curves=[p for p in paths if p["type"]=="s" and len(p["items"])>20 and b.x0<p["rect"].x0<p["rect"].x1<b.x1 and b.y0<p["rect"].y0<p["rect"].y1<b.y1]
        assert len(curves)==3
        for method,p in zip(METHODS,curves):
            labels=[float(m[1]) for text,rect in lines if b.x0<rect[0]<b.x1 and b.y0<rect[1]<b.y1 and (m:=re.fullmatch(method+r" = ([\d.]+)",text))]
            assert len(labels)==1 and all(i[0]=="l" for i in p["items"])
            pts=[p["items"][0][1]]+[i[2] for i in p["items"]]
            x=np.array([(a.x-x_ticks[0])/(x_ticks[-1]-x_ticks[0]) for a in pts])
            y=np.array([(a.y-y_ticks[0])/(y_ticks[-1]-y_ticks[0]) for a in pts])
            if x[0]>x[-1]:x=x[::-1];y=y[::-1]
            assert np.all(np.diff(x)>=-0.0001) and abs(x[0]-.01)<0.0001 and abs(x[-1]-.99)<0.0001
            grid=np.linspace(.01,.99,1000);values=np.interp(grid,x,y); area=float(np.trapz(np.abs(values-grid),grid))
            assert abs(area-labels[0])<.0055,(name,method,area,labels)
            result[name+"/"+method]=dict(printed_area=labels[0],area_from_vector_curve=area,plotted_vertices=len(x),
                coverage_at_nominal={str(t):float(np.interp(t,x,y)) for t in [.1,.25,.5,.67,.8,.9,.95]})
    return dict(status="PASS",method_doi="10.1038/s41592-024-02184-y",figure="2f",paper_pdf_sha256=hashlib.sha256(pdf.read_bytes()).hexdigest(),
        mouse_datasets=len(PANELS),predictors=METHODS,plotted_profiles=len(result),profiles=result,
        max_area_departure_from_printed=max(abs(v["printed_area"]-v["area_from_vector_curve"]) for v in result.values()),
        scope="Digitized plotted mouse curves and printed calibration areas. The source notebook reads separate per-fold result pickles. Vector paths preserve plotted detail but cannot give cell-level results.")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("pdf",type=Path);p.add_argument("out",type=Path)
    args=p.parse_args();args.out.write_text(json.dumps(inspect(args.pdf),indent=2)+"\n")
