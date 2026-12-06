"""Compare published vector panel marks with released per-allele and aggregated SHAP tables."""
import argparse
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal
import json
from pathlib import Path
import re

import fitz

from study_p238_prepare import reader

# Transcribed from the plotted x-axis in the publisher's PDF (supplement page 24).
QUANTITATIVE_AXIS = [
    "UKB MAF","CADD raw","BHLHE40","CTCF","cFos","H3K4me2, H3k9ac","H3K4me2","p300",
    "sift score","AlphaMissense score","PrimateAI score","condel score","polyphen score",
    "RBP-TARDBP","RBP-MBNL1","RBP-QKI2","RBP-QKI1","RBP-KHDRBS1","RBP-HNRNPD",
    "RBP-ELAVL1","RBP-QKI3","SpliceAI","AbSplice DNA",
]


def shap_figure(pdf, shap):
    with fitz.open(pdf) as source:
        geom = source[23].get_drawings()
    bars = sorted([shape["rect"] for shape in geom if shape["type"] == "f" and
                   len(shape["items"]) == 1 and shape["items"][0][0] == "re" and
                   4.70 < shape["rect"].width < 4.77 and abs(shape["rect"].y1 - 216.215) < .002],
                  key=lambda rect: rect.x0)
    assert len(bars) == len(QUANTITATIVE_AXIS)
    expected = {row["display_name"]:row["relative"] for row in shap["relative_bars"]}
    assert set(expected)==set(QUANTITATIVE_AXIS)
    errors = {key:abs(rect.height / bars[0].height - expected[key]) for key,rect in zip(QUANTITATIVE_AXIS,bars)}
    return dict(bars=len(bars), RNA_binding_bars=sum(n.startswith("RBP-") for n in errors),
                calibration="Divide the vector height by the source UKB MAF bar (normalized importance 1). Labels follow printed left-to-right order.",
                numeric_error_per_printed_bar=errors, max_abs_error=max(errors.values()),
                within_figure_tolerance=sum(x <= 1e-5 for x in errors.values()), figure_tolerance=1e-5,
                plotted_panel_letter="a", quantitative_chart_caption_letter="b", original_PDF_page=24)


def paper_panels(pdf, tables):
    results = {}
    with fitz.open(pdf) as source:
        for page, sheet, hit_sheet, cohort in ((10,3,5,"BGVEX"),(11,2,4,"CMC")):
            doc=source[page]
            raw=defaultdict(list)
            for rbp,model,variant,ref,alt in tables[sheet][1:]:
                raw[rbp].append(abs(float(alt)-float(ref)))
            other=defaultdict(list)
            for rbp,model,variant,ref,alt in tables[5-sheet][1:]:
                other[rbp].append(abs(float(alt)-float(ref)))
            hit={rbp:Decimal(p) for rbp,p in tables[hit_sheet][1:]}
            geom=doc.get_drawings()
            contours=[s for s in geom if s["type"]=="s" and s["color"]
                      and .94<s["color"][0]<.95 and len(s["items"])>30]
            labels=[w for w in doc.get_text("words") if w[4] in hit]
            ps=[s for block in doc.get_text("dict")["blocks"] for line in block.get("lines",[])
                for s in line["spans"] if re.search(r"P[−-]value:",s["text"])]
            ticks=[s["rect"] for s in geom if s["type"]=="s" and abs(s["rect"].width)<.001
                   and 2.5<s["rect"].height<2.63]
            xs=sorted({round(t.x0,3) for t in ticks})
            # Some CMC panels have their own bottom axis. Reduce sub-point path-coordinate duplication.
            xx=[]
            for value in xs:
                if not xx or value-xx[-1]>.05:
                    xx.append(value)
            assert len(contours)==len(hit)==len(labels) and len(ps)==(len(hit) if page==10 else 0)
            panels=[]
            for contour in contours:
                rect=contour["rect"]
                near=[w for w in labels if w[0]<rect.x0+85 and w[2]>rect.x0+20 and abs(w[3]-rect.y0)<25]
                assert len(near)==1, near
                rbp=near[0][4]
                tagged=[s["text"].split(":",1)[1].strip().replace("−","-") for s in ps if
                        rect.x0+20<s["bbox"][0]<rect.x0+90 and rect.y0<s["bbox"][1]<rect.y1]
                assert len(tagged)==(1 if page==10 else 0)
                published=Decimal(tagged[0]) if tagged else None
                agrees=(abs(published-hit[rbp])<=Decimal(10)**published.as_tuple().exponent) if tagged else None
                axis=[v for v in xx if rect.x0<v<rect.x0+106]
                assert len(axis)==5, (rbp,axis,xx)
                x0,x1=axis[0],axis[-1]
                scale=(x1-x0)/.1
                ys=sorted(raw[rbp])
                other_values=sorted(other[rbp])
                # PDF vectors store rounded drawing coordinates. Bound the CDF by the two
                # empirical CDF values within +/- 0.00002 score of each queried x value.
                points=[(s[2].x,s[2].y) for s in contour["items"] if s[0]=="l"]
                # ggplot2 returns the step's terminal horizontal line to the viewport edge
                # when the last observed score extends past that edge.
                if points[-1][0] < points[-2][0] and abs(points[-1][1]-points[-2][1])<.015:
                    points=points[:-1]
                assert all(a[0]<=b[0]+.015 for a,b in zip(points,points[1:]))
                probe_count=near_curve=near_other=0
                worst=0
                max_beyond_tolerance=0
                for k in range(1,101):
                    delta=(k-.43)*.001
                    xpos=x0+delta*scale
                    y=next((yy for x,yy in reversed(points) if x<=xpos),rect.y1)
                    height=(rect.y1-y)/rect.height
                    expected=bisect_right(ys,delta)/len(ys)
                    lo=bisect_right(ys,delta-.00002)/len(ys); hi=bisect_right(ys,delta+.00002)/len(ys)
                    outside=max(lo-height,height-hi,0)
                    near_curve+=outside<.0004
                    other_lo=bisect_right(other_values,delta-.00002)/len(other_values)
                    other_hi=bisect_right(other_values,delta+.00002)/len(other_values)
                    near_other+=max(other_lo-height,height-other_hi,0)<.0004
                    worst=max(worst,abs(height-expected))
                    max_beyond_tolerance=max(outside,max_beyond_tolerance)
                    probe_count+=1
                panels.append(dict(rbp=rbp,score_rows=len(ys),figure_p=str(published) if tagged else None,
                    table_p=float(hit[rbp]),p_within_last_printed_unit=agrees,
                    ecdf_probes=probe_count,ecdf_within_tolerance=near_curve,
                    other_cohort_ecdf_within_tolerance=near_other,
                    max_abs_ecdf_difference=worst,max_beyond_horizontal_tolerance=max_beyond_tolerance))
            results[cohort]=dict(panels=sorted(panels,key=lambda x:x["rbp"]),paper_figure="S10" if page==10 else "S11")
    return results


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refs",type=Path,required=True);ap.add_argument("--shap",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    result=dict(P154=shap_figure(args.refs/"P154-supp.pdf",json.loads(args.shap.read_bytes())),
                P238=paper_panels(args.refs/"P238-supp.pdf",reader(args.refs/"P238-s3.xlsx")))
    args.out.write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result["P154"]))
    for cohort,v in result["P238"].items():
        print(cohort,sum(x["ecdf_within_tolerance"] for x in v["panels"]),sum(x["p_within_last_printed_unit"] is True for x in v["panels"]),[(x["rbp"],x["ecdf_within_tolerance"]) for x in v["panels"]])
