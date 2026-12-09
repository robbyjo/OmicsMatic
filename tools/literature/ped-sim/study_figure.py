"""Compare the P078 deposited simulated pairs with calibrated P078 and P025 figure rasters."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
import re
from statistics import mean
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import pymupdf

RELATIONS = {
    "Full Sib": ("sib", 1, "g2-b1-i1", "g2-b2-i1"), "Uncle/Aunt": ("av1", 2, "g2-b2-i1", "g3-b1-i1"),
    "Via Full Sib Deg. 3": ("av2", 3, "g2-b2-i1", "g4-b1-i1"), "Via Full Sib Deg. 4": ("av3", 4, "g2-b2-i1", "g5-b1-i1"),
    "Via Full Sib Deg. 5": ("av3", 5, "g2-b2-i1", "g6-b1-i1"), "Via Full Sib Deg. 6": ("av5", 6, "g2-b2-i1", "g7-b1-i1"),
    "Parent": ("par", 1, "g2-b1-i1", "g3-b1-i1"), "Great Parent": ("gp1", 2, "g1-b1-i1", "g3-b1-i1"),
    "Ancestral Deg. 3": ("gp2", 3, "g1-b1-i1", "g4-b1-i1"), "Ancestral Deg. 4": ("gp3", 4, "g1-b1-i1", "g5-b1-i1"),
}
THRESHOLDS = (8, 12, 16, 20)
P078_PDF = "PMC10786714.1.pdf"
P025_PDF = "PMC11839475.1.pdf"
BOOK = "41588_2023_1582_MOESM6_ESM.xlsx"
PINS = {P078_PDF:"e92704ea7d94bb80f1c82c2a7e0800169965a78260768dd1ffcf83aa041bc5a2",
        P025_PDF:"424f19560a1b0284255e1eeff63d1659a8fa0d56363daf671e25080b067e555a",
        BOOK:"289e60b2b78b909482f06ec1b2c0ec72faea0071b12782c56ca848c7af024f63",
        "process_pedsim.ipynb":"f1a97fece2b94c90f591b3f39e932ac24d66c719d691818b9d8c20a01aa4f396",
        "plot_ibd_scatter.ipynb":"3cb1cac583df9c6543c2f385ba59ea27fb540c5b85df8133c630e8d5f2112c4e",
        "run_pedsim.ipynb":"43f27902c2336f2feb9b98b4b2c5a959b7dbbed6ec464ab816771e3f6df8cb71"}
XLS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def workbook(source):
    with ZipFile(source) as z:
        sheets = list(ET.fromstring(z.read("xl/workbook.xml")).iter(XLS+"sheet"))
        assert sheets[1].get("name") == "Table2_3b" and sheets[1].get("sheetId") == "2"
        strings = ["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
    rows = []
    for row in sheet.findall("./"+XLS+"sheetData/"+XLS+"row"):
        values = []
        for c in row:
            v = c.findtext(XLS+"v")
            values.append(strings[int(v)] if c.get("t")=="s" else v)
        rows.append(values[:12])
    return [dict(zip(rows[0], row)) for row in rows[1:]]


def notebook_table(source, cell):
    j = json.loads(source.read_bytes())
    tag = j["cells"][cell]["outputs"][0]["data"]["text/html"]
    html = "".join(tag)
    start = html.index("<table")
    root = ET.fromstring(html[start:html.index("</table>", start)+8])
    names = ["".join(c.itertext()) for c in root.find(".//thead/tr")][1:]
    return [dict(zip(names, ["".join(c.itertext()) for c in row.findall("td")])) for row in root.findall(".//tbody/tr")]


def model_figure(page, tick_x, tick_y, clip, scale=4):
    """Recover linear coordinates from 8 x ticks and independent y ticks; sample the published RGB render."""
    strokes = [(a[1],a[2]) for d in page.get_drawings() if d["type"]=="s"
               for a in d["items"] if a[0]=="l"]
    xx = sorted(set(round(a.x,4) for a,b in strokes if abs(a.x-b.x)<0.03 and
                    abs(a.y-tick_x[0])<0.15 and abs(b.y-tick_x[1])<0.15 and a.x>clip[0]-2))
    yy = sorted(set(round(a.y,4) for a,b in strokes if abs(a.y-b.y)<0.03 and
                    abs(a.x-tick_y[0])<0.15 and abs(b.x-tick_y[1])<0.15), reverse=True)
    if len(xx)!=8 or len(yy) not in (5,7):
        raise ValueError(f"Unexpected tick locations: {xx}, {yy}")
    sx = (xx[-1]-xx[0])/3500
    sy = (yy[-1]-yy[0])/((len(yy)-1)*10)
    assert max(abs(xx[0]+500*i*sx-v) for i,v in enumerate(xx)) < .03
    assert max(abs(yy[0]+10*i*sy-v) for i,v in enumerate(yy)) < .03
    pix = page.get_pixmap(matrix=pymupdf.Matrix(scale, scale), clip=pymupdf.Rect(clip), alpha=False)
    raw = pix.samples
    def sample(x,y):
        x = round((xx[0]+x*sx)*scale-.5)-pix.x
        y = round((yy[0]+y*sy)*scale-.5)-pix.y
        if 0<=x<pix.width and 0<=y<pix.height:
            i=3*(y*pix.width+x)
            return tuple(raw[i:i+3])
        return 255,255,255
    def ink(cm, count, radius):
        cx=(xx[0]+cm*sx)*scale-.5-pix.x
        cy=(yy[0]+count*sy)*scale-.5-pix.y
        low_x,high_x=math.ceil(cx-radius),math.floor(cx+radius)
        low_y,high_y=math.ceil(cy-radius),math.floor(cy+radius)
        for y in range(max(0,low_y),min(pix.height-1,high_y)+1):
            for x in range(max(0,low_x),min(pix.width-1,high_x)+1):
                if (x-cx)**2+(y-cy)**2<=radius**2:
                    r,g,b=raw[3*(y*pix.width+x):3*(y*pix.width+x)+3]
                    if max(r,g,b)-min(r,g,b)>=24 and min(r,g,b)<211 or max(r,g,b)<140:
                        return True
        return False
    return {"x_ticks_points":xx,"y_ticks_points":yy,"render_pixels_per_point":scale}, ink, sample


def main(source, output):
    for file, pin in PINS.items():
        if hashlib.sha256((source/file).read_bytes()).hexdigest()!=pin:
            raise ValueError(file+" changed")
    figures = {"P078":(P078_PDF,3,(309.598,307.422),(318.190,316.014),(315,62,560,310)),
               "P025":(P025_PDF,11,(378.92,382.42),(149.32,145.82),(145,50,486,382))}
    docs = {k:pymupdf.open(source/v[0]) for k,v in figures.items()}
    panels = {k:model_figure(docs[k][v[1]],*v[2:]) for k,v in figures.items()}
    rows = workbook(source/BOOK)
    pairs = {(r["iid1"],r["iid2"]):r for r in rows}
    assert len(pairs)==len(rows)==901
    groups = defaultdict(list)
    for r in rows:
        group=r["relationship"]; prefix,_,first,second=RELATIONS[group]
        m=re.fullmatch(re.escape(prefix)+r"(\d+)_"+first,r["iid1"])
        assert m and r["iid2"]==f"{prefix}{m[1]}_{second}"
        n=[float(r[f"n_IBD>{t}"]) for t in THRESHOLDS]
        sums=[float(r[f"sum_IBD>{t}"]) for t in THRESHOLDS]
        assert n==sorted(n,reverse=True) and sums==sorted(sums,reverse=True)
        assert all(count.is_integer() and count>=0 and (total==0 if count==0 else total>count*t)
                   for count,total,t in zip(n,sums,THRESHOLDS))
        groups[group].append((int(m[1]),r))
    summaries = {}
    for group, values in groups.items():
        assert {v[0] for v in values}==({100} if group=="Parent" else set(range(1,101)))
        counts=[float(r["n_IBD>12"]) for _,r in values]
        lengths=[float(r["sum_IBD>12"]) for _,r in values]
        summaries[group]={"pairs":len(values),"first_iid1":values[0][1]["iid1"],"first_iid2":values[0][1]["iid2"],
            "mean_n_gt12":mean(counts),"mean_cM_gt12":mean(lengths),"sums_gt12_range_cM":[min(lengths),max(lengths)],
            "counts_gt12_range":[int(min(counts)),int(max(counts))],
            "marked_neighborhoods":{k:{str(rad):sum(fn(x,y,rad) for x,y in zip(lengths,counts)) for rad in (2,4,8)}
                                    for k,(_,fn,_) in panels.items()}}
    saved = {"parent_filtered":notebook_table(source/"plot_ibd_scatter.ipynb",10),
             "gp1_no_marker_map":notebook_table(source/"process_pedsim.ipynb",32),
             "gp1_with_marker_map":notebook_table(source/"process_pedsim.ipynb",33)}
    inspected = {}
    for name, samples in saved.items():
        inspected[name]=[]
        for r in samples:
            w=pairs[(r["iid1"],r["iid2"])]
            compared={}
            for label,row in [("workbook",w),("saved_notebook",r)]:
                x=float(row["sum_IBD>12"]);y=float(row["n_IBD>12"])
                compared[label]={"sum_gt12_cM":x,"count_gt12":int(y),"max_cM":float(row["max_IBD"]),
                    "figure_neighborhood_has_ink":{k:fn(x,y,4) for k,(_,fn,_) in panels.items()}}
            inspected[name].append({"iid1":r["iid1"],"iid2":r["iid2"],**compared})
    isolated_parent = {}
    for label, (_, _, pixel) in panels.items():
        # This rectangle encloses the isolated parent triangle, excludes other simulated clouds and is above the legends.
        pts=[]
        for x in range(3090,3410):
            for i in range(1900,2301,2):
                y=i/100
                r,g,b=pixel(x,y)
                if b-r>=16 and g>r and r<195:
                    pts.append((x,y))
        if not pts: raise ValueError(label+" missing parent mark")
        isolated_parent[label]={"qualified_dark_blue_samples":len(pts),
            "colored_extent_cM":[min(x for x,y in pts),max(x for x,y in pts)],
            "colored_extent_count":[min(y for x,y in pts),max(y for x,y in pts)],
            "centroid_cM":round(mean(x for x,y in pts),2),"centroid_count":round(mean(y for x,y in pts),3)}
    note=json.loads((source/"run_pedsim.ipynb").read_bytes())
    logs={}
    for c in note["cells"]:
        for out in c.get("outputs",[]):
            t="".join(out.get("text",[]))
            if "Random seed:" in t:
                logs[re.search(r"Def file:\s+par/ibd/(\w+)\.def",t)[1]] = {
                    "banner":re.search(r"Pedigree simulator!\s+(v[\d.]+)",t)[1],
                    "seed":int(re.search(r"Random seed:\s+(\d+)",t)[1]),
                    "founders_for_optional_VCF":int(re.search(r"with (\d+) founders",t)[1])}
    assert set(logs)=={"parent","sib","av5"}
    # Shift the same coordinates before measuring chance overlap with other points or annotations.
    offsets = [(0,0),(-200,0),(200,0),(0,-3),(0,3)]
    shifted = {}
    for name, (_, ink, _) in panels.items():
        shifted[name] = {}
        for dx,dy in offsets:
            points = [(float(r["sum_IBD>12"])+dx,float(r["n_IBD>12"])+dy) for r in rows]
            in_frame = [(x,y) for x,y in points if 0 <= x <= 3500 and 0 <= y <= 48]
            shifted[name][f"{dx},{dy}"] = {"in_common_axis_window":len(in_frame),
                "marked_within_two_pixels":sum(ink(x,y,2) for x,y in in_frame)}
    result={"status":"PASS","input_sha256":PINS,"renderer":"PyMuPDF "+pymupdf.VersionBind,
            "sheet":"Table2_3b","distinct_pairs":len(rows),"simulator_stdout":logs,
            "axis_calibration":{k:panel[0] for k,panel in panels.items()},
            "neighborhood_method":"At 4 pixels per PDF point, test any pixel within a radius of 2, 4 or 8 pixels. Qualifying ink has RGB range >=24 and minimum <211, or all channels <140. Overlapping symbols, overlays, boundaries and legends make this a coordinate-consistency measure; the scan cannot assign marker identity.",
            "offset_controls_dx_cM_dy_count":shifted,"class_summary":summaries,"notebook_examples":inspected,"isolated_parent_mark":isolated_parent}
    with output.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir",type=Path)
    parser.add_argument("output_json",type=Path)
    a=parser.parse_args()
    main(a.source_dir,a.output_json)
