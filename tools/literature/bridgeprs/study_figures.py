"""Read author vector symbols, tick marks and numeric axis labels from P076's figures."""
import argparse
import csv
import json
import re
import statistics
from pathlib import Path
import numpy as np
import pymupdf

METHODS = ["PRSice-meta","PRS-CS-mult","PRS-CSx","BridgePRS"]
POPULATIONS = ["AFR","SAS","EAS"]


def method(path):
    color = path.get("fill")
    if not color:
        return None
    values = [(0.45,.77,.46),(.42,.68,.84),(.62,.60,.78),(.98,.42,.29)]
    delta = [max(abs(x-y) for x,y in zip(rgb,color)) for rgb in values]
    return METHODS[int(np.argmin(delta))] if min(delta)<.018 else None


def calibration(position, labels):
    assert len(position) == len(labels) >= 4
    slope, intercept = np.polyfit(position, labels, 1)
    residual = max(abs(np.asarray(position)*slope + intercept - np.asarray(labels)))
    assert residual < 4e-5, (position,labels,residual)
    return lambda x: float(slope*x+intercept)


def number(token):
    try:
        return float(token.replace("−","-"))
    except ValueError:
        return None


def lines(paths):
    return [(a,b) for path in paths for kind,*points in path["items"] if kind=="l" for a,b in [points]]


def forest(page, cohort):
    words = page.get_text("words")
    drawings = page.get_drawings()
    segments = lines(drawings)
    bounds = [0,216,389,595] if cohort=="BioMe" else [0,222,382,595]
    base = 241.17 if cohort=="BioMe" else 328.90
    data = []
    for pop, left, right in zip(POPULATIONS,bounds,bounds[1:]):
        ticks = sorted(set(round(a.x,4) for a,b in segments if left<a.x<right and abs(a.x-b.x)<.012
                           and min(abs(a.y-base),abs(b.y-base))<.04 and 2.4<abs(a.y-b.y)<3.8))
        tickwords = sorted(((v[0]+v[2])/2,number(v[4])) for v in words if left<v[0]<right and base+1<v[1]<base+9 and number(v[4]) is not None)
        if cohort=="UKB":
            ticks=[min(ticks,key=lambda x:abs(x-anchor)) for anchor,_ in tickwords]
        convert = calibration(ticks,[x[1] for x in tickwords])
        people = sorted([v for v in words if left<v[0]<right and 70<v[1]<base-3 and re.fullmatch(r"\d{3,4}|[1-9],\d{3}",v[4])],key=lambda s:s[1])
        # Each trait label is left of its participant count on the same baseline.
        phenotypes = []
        for whom in people:
            label = " ".join(w[4] for w in sorted(words) if left<w[0]<whom[0]-2 and abs(w[1]-whom[1])<.11)
            phenotypes.append((label,int(whom[4].replace(",",""))))
        for m in METHODS:
            points = sorted([(p["rect"].y0+p["rect"].height*.5,p["rect"].x0+p["rect"].width*.5)
                             for p in drawings if p['type'] in ('f','fs') and method(p)==m and 1<p["rect"].width<2.5
                             and left<p["rect"].x0<right],key=lambda r:r[0])
            assert len(points)==len(phenotypes), (cohort,pop,m,len(points),len(phenotypes))
            for (y,x),(trait,n),word in zip(points,phenotypes,people):
                assert trait and abs(y-(word[1]+word[3])/2)<9
                data.append(dict(cohort=cohort,population=pop,trait=trait,n=n,method=m,r2=convert(x)))
    return data


def box_medians(page):
    plots = page.get_drawings()
    lineset = lines(plots)
    words = page.get_text('words')
    out = {}
    for cohort,(lo,hi) in [('UKB',(60,175)),('BioMe',(236,349))]:
        for pop,left,right in zip(POPULATIONS,[35,220,390],[220,390,570]):
            marks = [(max(a.x,b.x),a.y) for a,b in lineset if abs(a.y-b.y)<.02 and 2<abs(a.x-b.x)<3
                     and left<a.x<right and lo<a.y<hi]
            xpos = min(x for x,y in marks)
            coords = sorted({round(y,4) for x,y in marks if abs(x-xpos)<.01},reverse=True)
            labels = sorted(number(w[4]) for w in words if xpos-27<w[0]<xpos-1 and lo-3<w[1]<hi and number(w[4]) is not None)
            convert = calibration(coords,labels)
            for path in plots:
                rect = path['rect']
                m = method(path)
                if m and left<rect.x0<right and lo<rect.y0<hi and rect.width>10:
                    ys = [a.y for a,b in lineset if abs(a.y-b.y)<.02 and
                          abs(min(a.x,b.x)-rect.x0)<.03 and abs(max(a.x,b.x)-rect.x1)<.03 and rect.y0-.02<a.y<rect.y1+.02]
                    assert len(ys)==1, (m,ys)
                    out[cohort,pop,m] = convert(ys[0])
    assert len(out)==24
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--table",type=Path,required=True)
    args=p.parse_args()
    with pymupdf.open(args.refs/"PMC10786716.1.pdf") as pdf:
        rows=forest(pdf[5],"BioMe")+forest(pdf[16],"UKB")
        medians=box_medians(pdf[4])
    assert len(rows)==308
    with args.table.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader();writer.writerows(rows)
    results=[]
    for key, measured in medians.items():
        cohort,pop,m=key
        series=[r for r in rows if (r["cohort"],r["population"],r["method"])==key]
        values=[r["r2"] for r in series]
        results.append(dict(cohort=cohort,population=pop,method=m,traits=len(values),min_n=min(r["n"] for r in series),
                            max_n=max(r["n"] for r in series),forest_mean=statistics.mean(values),
                            forest_median=statistics.median(values),box_median=measured,
                            absolute_median_discrepancy=abs(measured-statistics.median(values))))
    subset={r["method"]:r for r in results if r["cohort"]=="BioMe" and r["population"]=="AFR"}
    ratio={k:subset["BridgePRS"][k]/subset["PRS-CSx"][k]-1 for k in ("forest_mean","forest_median","box_median")}
    with pymupdf.open(args.refs/"41588_2023_1583_MOESM1_ESM.pdf") as suppl:
        values = [float(t) for t in suppl[1].get_text().splitlines() if re.fullmatch(r"0\.\d{4}",t)]
    assert values==[.0413,.0403,.0413,.0359,.0683,.0688,.0694,.0646]
    result=dict(status="PASS",paper_figure="main 3 and 4, Extended Data 5",marker_ordinates_read=len(rows),
                box_medians_read=len(medians),population_method_estimates=results,african_biome_relative_gain=ratio,
                maximum_difference_across_rendered_medians=max(r["absolute_median_discrepancy"] for r in results),
                supplementary_table1_imputed_F_then_P_and_genotyped_F_then_P=dict(AFR=values[:4],SAS=values[4:]))
    args.out.write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    main()
