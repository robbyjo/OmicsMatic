"""Check association tables against the published plot geometry and supplementary lead records."""
import argparse
import bisect
import csv
import json
import math
from pathlib import Path
import re

import numpy as np
import openpyxl
from pypdf import PdfReader


def chart_match(panels, pdf):
    source = list(csv.DictReader((panels/"R034-Ala"/"region.tsv").open(),delimiter="\t"))
    positions = [int(r["position"]) for r in source]
    scores = [-math.log10(float(r["p"])) for r in source]
    data = pdf.pages[0].get_contents().get_data().decode("latin1")
    origin = r"q 1 0 0 1 ([\d.]+) ([\d.]+) cm 0 0 m "
    xs = [float(x) for x,_ in re.findall(origin+r"0 -7\.2 l S Q",data)]
    ys = [float(y) for _,y in re.findall(origin+r"-7\.2 0 l S Q",data)]
    assert len(xs)==5 and len(ys)==8
    # Original labels span 0.6–1.4 Mb and 0–14 at these five/eight ticks.
    slope_x=(xs[-1]-xs[0])/800000
    slope_y=(ys[-1]-ys[0])/14
    circles = [(float(x)+3.6,float(y)) for x,y in re.findall(origin+r"0 1\.98 1\.62 3\.6 3\.6 3\.6 c",data)]
    edges = []
    tol=0.01
    for x,y in circles:
        pos=600000+(x-xs[0])/slope_x
        left=bisect.bisect_left(positions,pos-tol/slope_x)
        right=bisect.bisect_right(positions,pos+tol/slope_x)
        edges.append([j for j in range(left,right) if abs(y-(ys[0]+scores[j]*slope_y))<=tol])
    assigned={}
    def match(i,seen):
        for j in edges[i]:
            if j in seen:
                continue
            seen.add(j)
            if j not in assigned or match(assigned[j],seen):
                assigned[j]=i
                return True
        return False
    n=sum(match(i,set()) for i in range(len(edges)))
    return dict(published_circles=len(circles), source_allele_records=len(source), one_to_one_matches=n,
                tolerance_pdf_points_per_axis=tol, x_tolerance_bp=tol/slope_x,y_tolerance_neglog10=tol/slope_y,
                unmatched_source=[source[j] for j in range(len(source)) if j not in assigned],
                x_ticks=xs,y_ticks=ys)


def axis_centre(grey,axis,fixed,centre):
    window=range(centre-4,centre+5)
    if axis=="x":
        found=[i for i in window if grey[fixed,i]<175]
    else:
        found=[i for i in window if grey[i,fixed]<175]
    if not found:
        raise ValueError("Printed tick not found")
    return (min(found)+max(found))/2


def check_alpl(root):
    image=PdfReader(root/"R040-article.pdf").pages[16].images[0].image
    if image.size!=(4335,3836):
        raise ValueError("Unexpected publisher image dimensions")
    colour=np.asarray(image.convert("RGB"),dtype=int)
    grey=np.asarray(image.convert("L"))
    x0=axis_centre(grey,"x",3465,287)
    x4=axis_centre(grey,"x",3465,1234)
    study=json.loads((root/"panels"/"panels.json").read_text())
    result={}
    for k,box,zero,top,upper,x_tick in [
        ("R040-P",(400,750,180,340),664,193,10,159),
        ("R040-ALP",(805,1030,900,1100),1400,970,15,159),
    ]:
        xl,xr,yt,yb=box
        r,g,b=colour[yt:yb,xl:xr].transpose(2,0,1)
        mask=(r>85)&(r>1.5*g)&(b>1.7*g)&(b>90)&(b>1.15*r)
        y,x=np.where(mask)
        xpos=xl+float(np.median(x)); ypos=yt+float(np.median(y))
        y0=axis_centre(grey,"y",x_tick,zero)
        y1=axis_centre(grey,"y",x_tick,top)
        pos=21600000+(xpos-x0)*400000/(x4-x0)
        score=upper*(y0-ypos)/(y0-y1)
        result[k]=dict(purple_pixels=int(mask.sum()),pixel_centre=[xpos,ypos],x_tick_centres=[x0,x4],
                       y_tick_centres=[y0,y1],graphical_bp=pos,graphical_neglog10_p=score,
                       abs_bp_delta=abs(pos-study[k]["lead_pos"]),
                       abs_neglog10_p_delta=abs(score-study[k]["lead_neglog10"]))
    return result


def plot_index(pdf, sheet):
    published=list(sheet.values)[2:]
    tab={str(r[0]):r for r in published if r[0] is not None}
    checks=[]
    for n,page in enumerate(pdf.pages,1):
        # Titles and marker labels are literal PDF text in the original R graphics.
        data=page.get_contents().get_data().decode("latin1")
        title=re.search(r"Tm\s*\((\d+_\d+):([^()]*)\)\s*Tj",data)
        chrompos=set(re.findall(r"\(chr(\d+):(\d+)\)\s*Tj",data))
        if title is None:
            text=page.extract_text().splitlines()[0].strip()
            k,_,trait=text.partition(":")
        else:
            k,trait=title.groups()
        r=tab.get(k)
        normal=lambda v:str(v).lower().replace("−","").replace("-","").replace("_","").replace(" ","")
        checks.append((n,k,trait,r is not None and normal(trait)==normal(r[4]),
                       r is not None and (str(r[1]),str(r[5]).split(":")[1]) in chrompos))
    return dict(pdf_pages=len(checks),source_regions=len(tab),same_trait=sum(a[3] for a in checks),
                same_lead_position=sum(a[4] for a in checks),unmatched=[a for a in checks if not all(a[3:])])


def calculate(root):
    pdf=PdfReader(root/"R034-regional.pdf")
    w=openpyxl.load_workbook(root/"41586_2024_7148_MOESM6_ESM.xlsx",read_only=True,data_only=True)
    try:
        sheet=w["TableS4_276_associated_regions"]
        index=plot_index(pdf,sheet)
        a=next(r for r in sheet.values if r[0]=="1_1")
        lead034=dict(source_id=a[5],rsid=a[6],p=a[13],rounded_neglog10=a[14],contributing_cohorts=a[15])
    finally:
        w.close()
    w=openpyxl.load_workbook(root/"41586_2025_10054_MOESM3_ESM.xlsx",read_only=True,data_only=True)
    try:
        cases={r[1]:dict(rsid=r[4],position=int(str(r[6]).replace(",","")),p=r[14].strip(),
                         marginal_p=r[17].strip()) for r in w["TableS6"].values if r[0]=="UKB" and r[3]=="ALPL"
               and r[9]=="Combined on the Cauchy distribution" and r[1] in ("P","ALP")}
    finally:
        w.close()
    return dict(R034_all_pages=index,R034_published=index["pdf_pages"],R034_alanine_lead=lead034,
                R034_vector_geometry=chart_match(root/"panels",pdf),R040_S6=cases,
                R040_raster_geometry=check_alpl(root))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage",type=Path)
    print(json.dumps(calculate(parser.parse_args().stage),indent=2,allow_nan=False))
