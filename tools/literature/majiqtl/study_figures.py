"""Check count annotations and digitize calibrated original P190 figures; input PDFs are hash-pinned."""
import argparse
import collections
import hashlib
import json
import statistics
from pathlib import Path
import pymupdf as pdf

TISSUES=["brain_cerebellum","heart_left_ventricle","whole_blood","lung","liver"]

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def bars(page):
    drawings = page.get_drawings()
    ticks=sorted((s["rect"].y0 for s in drawings if 92.95<s["rect"].x0<92.98 and
                  94.50<s["rect"].x1<94.55 and s["rect"].height==0 and 52<s["rect"].y0<166),reverse=True)
    assert len(ticks)==9
    scale=(ticks[0]-ticks[-1])/8000
    colors={(0.4,.761,.647):"sGenes",(.988,.553,.384):"dGenes",(.553,.627,.796):"iGenes",(.906,.541,.765):"isoGenes"}
    rows=[]
    for tissue,x in zip(TISSUES,[126.01,174.45,222.88,271.32,319.76]):
        counts={}
        green=[]
        for s in drawings:
            r=s["rect"]
            color=tuple(round(v,3) for v in (s.get("fill") or ()))
            if color in colors and abs(r.x0-x)<.025 and abs(r.width-19.375)<.02 and r.y1<=165.22:
                counts[colors[color]]=r.height/scale
            if color==(.4,.761,.647) and x-19.4<r.x0<x-.001 and r.x1<=x+.02 and 80<r.y0<r.y1<165.22:
                green.append(r)
        assert len(counts)==4 and green
        leaf=(max(r.y1 for r in green)-min(r.y0 for r in green))/scale
        rows.append({"tissue":tissue,"stack_segments_estimated":{k:round(v) for k,v in counts.items()},
                     "stack_total_estimated":round(sum(counts.values())),"leafcutter_estimated":round(leaf),
                     "ratio":sum(counts.values())/leaf})
    return {"page":7,"figure":"1A","method":"Vector bar heights divided by the nine-point 0–8000 axis calibration. Integer rounding yields graphical estimates.","tick_y_pdf_points":ticks,"pdf_points_per_1000":1000*scale,"rows":rows}

def scatter(page):
    im=page.get_pixmap(matrix=pdf.Matrix(2.7,2.7),clip=pdf.Rect(64,47,274,210),alpha=False)
    # Tick labels read from the PDF. A tick extends to the left of the vertical axis.
    anchors=[]
    for center,label in [(93,6000),(178,5500),(263,5000),(349,4500)]:
        yy=[y for y in range(center-3,center+4) if max(im.pixel(124,y))<110]
        anchors.append([statistics.mean(yy),label])
    s,i=statistics.linear_regression(*zip(*anchors))
    result=[]
    for n,x in enumerate([162,195,227,260,292,325,357,390,422,455],1):
        measured={}
        for name,rgb in [("lambda_0",(13,8,135)),("lambda_5",(204,71,120))]:
            yy=[y for y in range(10,384) if min(sum((a-b)**2 for a,b in zip(im.pixel(u,y),rgb))
                                                 for u in range(x-2,x+3))<=9]
            assert 2<=len(yy)<=9 and max(yy)-min(yy)<10
            y=(min(yy)+max(yy))/2
            measured[name]={"y_pixel":y,"visible_rows":len(yy),"estimated_sgenes":round(s*y+i)}
        a,b=[measured[key]["estimated_sgenes"] for key in ("lambda_0","lambda_5")]
        result.append({"fdr":n/100,**measured,"relative_gain":b/a-1})
    assert .11<result[4]["relative_gain"]<.13
    return {"page":11,"figure":"3A","tissue":"brain_cerebellum","calibration_y_pixels_counts":anchors,
            "sgenes_per_pixel":s,"source_color_rgb":{"lambda_0":[13,8,135],"lambda_5":[204,71,120]},
            "digitization":"Colored marker interiors in the 0 and 5 legend colors. Overplotting and marker width permit several pixels of center uncertainty. Two pixels are approximately 12 sGenes; values are graphical estimates.",
            "published_relative_gain_at_fdr_0.05":0.12,"rows":result}

def venn(page):
    labels=collections.defaultdict(list)
    for x,y,_,__,word,*_ in page.get_text("words"):
        if word.isdigit() and int(word)>100 and 150<y<640:
            labels[round(y)].append((x,int(word)))
    assert len(labels)==5
    rows=[]
    for tissue,(_,words) in zip(TISSUES,sorted(labels.items())):
        w=[v for _,v in sorted(words)]
        assert len(w)==6 and w[1]+w[2]==w[4]+w[5]
        rows.append({"tissue":tissue,"excluding_retention_and_isoforms":dict(zip(["sgene_only","shared","egene_only"],w[:3])),
                     "all_sgenes":dict(zip(["sgene_only","shared","egene_only"],w[3:])),"invariant_egene_total":w[1]+w[2]})
    return {"supplement_page":16,"caption_page":17,"figure":"S9","source":"Thirty integer labels extracted in spatial order from ten Venn diagrams.","rows":rows}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for s in ["article","supplement","out"]:
        p.add_argument("--"+s,type=Path,required=True)
    a=p.parse_args()
    assert digest(a.article)=="1c77459a29f6b7c7d9b37086f6e795368c1223608d89ed1df9e1ad85ff506aa7"
    assert digest(a.supplement)=="468d4018f261f438654d873b539952dd157417910844d68de34be68e5d3678f0"
    with pdf.open(a.article) as article,pdf.open(a.supplement) as supplement:
        result={"status":"PASS","renderer":"PyMuPDF "+pdf.VersionBind,
                "figure_1a":bars(article[6]),"figure_3a":scatter(article[10]),"figure_s9":venn(supplement[15])}
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
