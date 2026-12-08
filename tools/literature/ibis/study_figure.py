"""Reconstruct the published ED2 means and standard errors, verify Supplementary Fig. 7 vectors.

Writes aggregate public statistics only. All reported replicate inputs come from the source
workbook, without simulated replacement, interpolation or filtering of genuine zeros.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile

S="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R="{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
BINS=["5-6","6-8","8-12","12-inf"]

def read_workbook(path):
    values={}
    with zipfile.ZipFile(path) as z:
        shared=["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        workbook=ET.fromstring(z.read("xl/workbook.xml"))
        rels={x.get("Id"):x.get("Target") for x in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        for sh in workbook.find(S+"sheets"):
            metric,caller,tech=re.fullmatch(r"(precision|sensitivity)_(ancIBD|ibis)\.(wgs|1240k)",sh.get("name")).groups()
            metric="recall" if metric=="sensitivity" else metric
            target=rels[sh.get(R+"id")]; t=ET.fromstring(z.read(target.lstrip("/") if target.startswith("/") else "xl/"+target))
            rows=t.find(S+"sheetData"); cols={}
            for c in rows[0]:
                if c.get("t")!="s":continue
                name=shared[int(c.findtext(S+"v"))]
                lo,hi,depth=re.fullmatch(r"\((\d+), (\d+|inf)\)cM_([\d.]+)x",name).groups()
                key=(caller,tech,lo+"-"+hi,float(depth),metric)
                cols[re.sub(r"\d","",c.get("r"))]=key
                assert key not in values;values[key]=[]
            assert len(cols)==(24 if tech=="wgs" else 16) and len(rows)==51
            for i,row in enumerate(rows[1:]):
                fields={re.sub(r"\d","",c.get("r")):c for c in row}
                assert float(fields["A"].findtext(S+"v"))==i
                for col,key in cols.items():
                    c=fields.get(col)
                    val=None if c is None else c.findtext(S+"v")
                    x=float(val) if val is not None and c.get("t") not in {"e","s"} else math.nan
                    assert math.isnan(x) or 0<=x<=1
                    values[key].append(x)
    assert len(values)==160
    return values

def figure_check(pdf,vals):
    import fitz
    page=fitz.open(pdf)[13]
    ds=page.get_drawings()
    vectors={}
    for caller,kind in [("ancIBD","fs"),("ibis","s")]:
        dots=[d for d in ds if d["type"]==kind and len(d["items"])==8 and d.get("color") and
              max(d["color"][:2])<0.01 and 0.49<d["color"][2]<0.51]
        centers=[((d["rect"].x0+d["rect"].x1)/2,(d["rect"].y0+d["rect"].y1)/2) for d in dots]
        # Both plotting panels share a legend in the upper left with seven filled and one hollow symbol.
        data=[(x,y) for x,y in centers if not (200<=x<=275 and 196<=y<=209)]
        assert len(data)==40
        vectors[caller]=data
    ticks=[((d["rect"].x0+d["rect"].x1)/2,(d["rect"].y0+d["rect"].y1)/2)
           for d in ds if d["type"]=="fs" and d.get("fill")==(0.,0.,0.) and len(d["items"])==1]
    xs=sorted({round(x,4) for x,y in ticks if 614<y<615 and 208<x<444});assert len(xs)==10
    ycoords=[]
    for lo,hi,lowval,highval in [(84,210,.3,.9),(218,345,.4,1.),(351,478,.65,1.),(485,613,.8,1.)]:
        ys=sorted({round(y,4) for x,y in ticks if lo<y<hi and abs(x-197.858)<.002})
        # Clipped lowest last-panel left tick is drawn on the adjacent right axis only.
        if lowval==.8:
            ys=sorted(set(ys)|{round(y,4) for x,y in ticks if 611<y<613 and abs(x-325.31)<.002})
        assert len(ys)>=6
        ycoords.append((ys[-1],ys[0],lowval,highval))
    bars=[d["rect"] for d in ds if d["type"]=="s" and len(d["items"])==1 and d.get("color") and max(d["color"][:2])<.01 and .49<d["color"][2]<.51]
    assert len(bars)==200
    errors=collections.defaultdict(list)
    bar_errors=collections.defaultdict(list)
    for caller,vec in vectors.items():
        for i,(x,y) in enumerate(vec):
            b,slot=divmod(i,10);tech="wgs" if slot<6 else "1240k"
            depth=([2,1,.75,.5,.25,.1]+[2,1,.75,.5])[slot]
            x0,x1=(xs[0],xs[4]) if tech=="wgs" else (xs[5],xs[9])
            y0,y1,v0,v1=ycoords[b]
            for m,v in [("recall",.2+.8*(x-x0)/(x1-x0)),("precision",v0+(v1-v0)*(y-y0)/(y1-y0))]:
                key=(caller,tech,BINS[b],depth,m);errors[m].append(abs(vals[key]["mean"]-v))
                offset=1 if caller=="ancIBD" else 3
            bx,by=bars[5*i+offset:5*i+offset+2]
            assert abs(bx.y1-bx.y0)<.001 and abs(by.x1-by.x0)<.001
            for m,se in [("recall",.4*abs(bx.x1-bx.x0)/(x1-x0)),("precision",abs(by.y1-by.y0)*abs(v1-v0)/(2*abs(y1-y0)))]:
                bar_errors[m].append(abs(vals[(caller,tech,BINS[b],depth,m)]["se"]-se))
    return dict(points=80,axis_coordinates=160,error_bars=160,maximum_standard_error_absolute_error={m:max(e) for m,e in bar_errors.items()},mean_absolute_error={m:statistics.mean(e) for m,e in errors.items()},
                maximum_absolute_error={m:max(e) for m,e in errors.items()})

def describe(vals):
    rows={}
    for key,x in vals.items():
        seen=[v for v in x if math.isfinite(v)]
        rows[key]=dict(n=len(seen),missing=50-len(seen),zeros=seen.count(0),mean=statistics.mean(seen),
                       se=statistics.stdev(seen)/math.sqrt(len(seen)) if len(seen)>1 else None)
    return rows

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook",type=Path);p.add_argument("pdf",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();a.out.mkdir(exist_ok=True)
    vals=read_workbook(a.workbook);rows=describe(vals);fig=figure_check(a.pdf,rows)
    with (a.out/"STUDY-FIGURE-STATISTICS.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["caller","technology","bin_cm","depth","metric","n","missing","zeros","mean","standard_error"])
        w.writerows([*k,*v.values()] for k,v in rows.items())
    grid={}
    for b in BINS:
        x=[v for (c,t,r,d,m),values in vals.items() if c=="ibis" and r==b and m=="recall" for v in values if math.isfinite(v)]
        grid[b]=next(n for n in range(1,135) if max(abs(v*n-round(v*n)) for v in x)<1e-10)
    scope=dict(status="PASS",workbook=a.workbook.name,workbook_sha256=hashlib.sha256(a.workbook.read_bytes()).hexdigest(),
               supplementary_pdf_sha256=hashlib.sha256(a.pdf.read_bytes()).hexdigest(),groups=len(rows),
               replicate_cells=sum(map(len,vals.values())),ibis_cells=sum(len(x) for k,x in vals.items() if k[0]=="ibis"),
               finite_values=sum(r["n"] for r in rows.values()),zero_values=sum(r["zeros"] for r in rows.values()),
               positive_ibis_precision_observations_bin_5_6=sum(r["n"]-r["zeros"] for k,r in rows.items() if k[0]=="ibis" and k[2]=="5-6" and k[4]=="precision"),
               ibis_recall_smallest_integer_grid_denominators=grid,figure_verification=fig)
    assert max(fig["maximum_absolute_error"].values())<0.001 and max(fig["maximum_standard_error_absolute_error"].values())<0.001
    (a.out/"STUDY-PUBLISHED.json").write_text(json.dumps(scope,indent=2)+"\n")
