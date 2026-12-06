"""Read the publisher's original structural-variation PDF paths and compare calibrated endpoints."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

import fitz
import numpy as np


def read_svg_blocks(path):
    with path.open() as src:
        return list(csv.DictReader(src,delimiter="\t"))


def colored(p):
    return tuple(round(x,3) for x in (p or []))


def points(shape,ordinate):
    xy=[v.x for op in shape["items"] for v in op[1:] if isinstance(v,fitz.Point) and abs(v.y-ordinate)<0.003]
    if not xy:
        raise ValueError("No identifiable endpoints in the original ribbon.")
    return min(xy),max(xy)


def ribbons(shapes,y0,y1,left,right,colors):
    rows=[]
    for shape in shapes:
        r=shape["rect"]
        if shape["fill"] is None or r.x0<left or r.x1>right or abs(r.y0-y0)>0.004 or abs(r.y1-y1)>0.004:
            continue
        kind=colors[colored(shape["fill"])]
        rows.append({"type":kind,"coordinates_pt":[*points(shape,r.y0),*points(shape,r.y1)]})
    return rows


def report(rows,native,slope,offset,tolerance,match):
    figure_types=Counter(v["type"] for v in rows)
    model_types=Counter(v["type"] for v in native)
    use=[(i,j) for i,j in match]
    paired=[]
    for i,j in use:
        nr=native[j]
        assert nr["type"]==rows[i]["type"]
        coords=[int(nr[k]) for k in ("reference_start","reference_end","query_start","query_end")]
        coords[:2]=sorted(coords[:2]);coords[2:]=sorted(coords[2:])
        differences=(np.asarray(rows[i]["coordinates_pt"])-offset)/slope-np.array(coords)
        paired.append({"figure_index":i,"native_index":j,"type":nr["type"],"native_endpoints_bp":coords,
                       "printed_endpoints_points":rows[i]["coordinates_pt"],"figure_minus_native_bp":[round(v) for v in differences]})
    errors=[abs(v) for row in paired for v in row["figure_minus_native_bp"]]
    return {"published_types":dict(figure_types),"reconstructed_types":dict(model_types),
            "unpaired_figure_blocks":len(rows)-len(use),"unpaired_native_blocks":len(native)-len(use),
            "linear_scale_points_per_Mb":1e6*slope,"axis_zero_points":offset,
            "physical_tolerance_points":tolerance,"physical_tolerance_bp":round(tolerance/slope),
            "paired_blocks":paired,"coordinate_endpoints_compared":len(errors),
            "endpoints_within_tolerance":int(sum(v*slope<=tolerance for v in errors)),"max_absolute_error_bp":max(errors,default=None)}


def grape(path,table):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="75f2feec17d375b3152d5f5d8c549c26ff8bd5ea6221967da2ca322960205893"
    doc=fitz.open(path);p=doc[2];shapes=p.get_drawings()
    words=p.get_text("words")
    assert any(w[4]=="WG" and 140<w[0]<146 and 199<w[1]<201 for w in words)
    ticks=sorted({s["rect"].x0 for s in shapes if s["rect"].width<.001 and
                 abs(s["rect"].y0-395.9575)<.001 and abs(s["rect"].y1-398.1675)<.001 and s["rect"].x0>160})
    assert len(ticks)==6
    labels=np.arange(6)*5e6
    slope,offset=np.polyfit(labels,ticks,1)
    residual=max(abs(np.asarray(ticks)-(labels*slope+offset)))
    # Round upward from the worst observed ruler error and allow 0.01 point for vector rounding.
    tol=float(np.ceil(residual*100)/100+0.01)
    rows=ribbons(shapes,201.8902,209.3212,169,465,{(.858,.858,.858):"SYN"})
    native=read_svg_blocks(table)
    longer=[i for i,r in enumerate(native) if r["type"]=="SYN" and
            max(abs(int(r["reference_end"])-int(r["reference_start"])),abs(int(r["query_end"])-int(r["query_start"])))>=10000]
    assert len(rows)==len(longer)==3 and len(native)==4
    ans=report(rows,native,slope,offset,tol,enumerate(longer))
    ans.update(figure="Fig. 1c, full chromosome 1, adjacent WG haplotypes 1 and 2",ruler_ticks_pt=ticks,
               maximum_tick_residual_points=residual,
               comparison_policy="Match the three reported ribbons and the three reconstructed syntenic intervals of at least 10 kb in reference order. Retain the unpaired shorter native terminal interval.",
               terminal_unpaired_native_bp={k:native[-1][k] for k in ["reference_start","reference_end","query_start","query_end"]})
    return ans


def bat(path,table):
    assert hashlib.sha256(path.read_bytes()).hexdigest()=="eba435257741bb9612be42a29535f4d844398ea340ff11129622abf0e87a1cf4"
    doc=fitz.open(path);shapes=doc[1].get_drawings()
    rows=ribbons(shapes,320.156,323.486,525,542,{(.896,.896,.896):"SYN",(.604,.804,.196):"translocation"})
    xs=sorted({round(p["rect"].x0,3) for p in shapes if 525<p["rect"].x0<551 and
               337.5<p["rect"].y0<337.7 and 2.40<p["rect"].height<2.45 and p["rect"].width<0.001})
    assert len(xs)==2
    slope=(xs[1]-xs[0])/50e6
    native=read_svg_blocks(table)
    precise_counts=dict(Counter(r["type"] for r in native))
    for row in native:
        if row["type"] in ("TRANS","INVTR"):
            row["type"]="translocation"
        elif row["type"] in ("DUP","INVDP"):
            row["type"]="duplication"
    # A two-tick ruler has no independent residual. Use only precise unambiguous
    # one-to-one matches across all four coordinates, within 0.02 printed point.
    tol=.02
    candidates={}
    for i,r in enumerate(rows):
        y=(np.asarray(r["coordinates_pt"])-xs[0])/slope
        for j,n in enumerate(native):
            if n["type"]!=r["type"]:
                continue
            value=sorted(map(int,(n["reference_start"],n["reference_end"])))+sorted(map(int,(n["query_start"],n["query_end"])))
            if max(abs(y-value))*slope<=tol:
                candidates.setdefault(i,[]).append(j)
    used=Counter(j for js in candidates.values() for j in js)
    match=[(i,js[0]) for i,js in candidates.items() if len(js)==1 and used[js[0]]==1]
    result=report(rows,native,slope,xs[0],tol,match)
    result.update(figure="Fig. 1e, chromosome V25; adjacent M. californicus and M. auriculus",ruler_ticks_pt=xs,
                  exact_native_syri_type_counts=precise_counts,
                  printed_ribbons=rows,comparison_policy="Use the printed legend's four classes; translocation includes TRANS and INVTR. Count only unique class-compatible pairs with all four projected endpoints inside 0.02 printed point. Retain every unmatched block.")
    return result


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case",choices=("grape","bat"));parser.add_argument("pdf",type=Path)
    parser.add_argument("blocks",type=Path);parser.add_argument("output",type=Path)
    a=parser.parse_args()
    try:
        result={"grape":grape,"bat":bat}[a.case](a.pdf,a.blocks)
        with a.output.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
    except Exception as exc:
        raise SystemExit("Figure comparison failed: "+str(exc)) from exc
