"""Independently count displayed bases in untouched REViewer SVGs by physical grid position."""
import re
from bisect import bisect_right
from collections import Counter, defaultdict
from pathlib import Path
import xml.etree.ElementTree as ET

COLORS = {"url(#OrangeWhiteOrange)": "#fc8d62", "url(#GreenWhiteGreen)": "#66c2a5"}


def read_svg(path):
    root = ET.parse(path).getroot()
    panel_y = sorted(int(re.match(r"M 10 (\d+) h", p.attrib["d"])[1])
                     for p in root.findall("{*}path")
                     if re.match(r"M 10 \d+ h \d+ v 18", p.attrib.get("d", "")))
    glyphs = defaultdict(list)
    for text in root.findall("{*}text"):
        glyphs[int(text.attrib["x"]), int(text.attrib["y"])].append(text.text)
    rectangles = defaultdict(list)
    for rect in root.findall("{*}rect"):
        y = int(rect.attrib["y"])
        rectangles[bisect_right(panel_y, y)].append(rect.attrib)
    results, sites, panels = [], [], []
    for h, y in enumerate(panel_y, 1):
        arrows = [line for line in root.findall("{*}line")
                  if line.get("marker-end") == "url(#arrow)" and int(line.get("y1")) == y-11]
        panels.append((h, len(arrows)))
        for index, arrow in enumerate(arrows, 1):
            x1, x2 = (int(arrow.attrib[k]) for k in ("x1", "x2"))
            midpoint = (x1+x2)//2
            labels = {int(t.split()[0]) for t in glyphs[midpoint,y-11] if t and t.endswith(" units")}
            assert len(labels) == 1
            n, = labels
            refs = [r for r in rectangles[h] if int(r["y"]) == y and x1 <= int(r["x"]) < x2]
            assert len(refs) == n and len({r["width"] for r in refs}) == 1
            color = COLORS[refs[0]["fill"]]
            xx = list(range(x1+5, x2, 10))
            sequence = "".join(glyphs[x,y+9][0] for x in xx)
            motif = sequence[:int(refs[0]["width"])//10]
            assert sequence == motif*n
            totals = [Counter() for x in xx]
            for r in rectangles[h]:
                if int(r["height"]) != 10 or r["fill"] not in (color,"#cdcdcd"):
                    continue
                left = int(r["x"])
                right = left + int(r["width"])
                for offset in range(max(0,(left-x1)//10), min(len(xx),(right-x1)//10)):
                    c = totals[offset]
                    if r["fill"] == color:
                        c["unique" if float(r["opacity"]) == 1 else "ambiguous"] += 1
                    else:
                        c["gray"] += 1
                        for t in glyphs.get((xx[offset],int(r["y"])+5),()):
                            if t and len(t) == 1: c[t if t in "ACGT" else "other"] += 1
            for i, c in enumerate(totals):
                sites.append((h,index,i,(x1-10)//10+i,sequence[i],*(c[k] for k in
                              ("unique","ambiguous","gray","A","C","G","T","other"))))
            unique, ambiguous, gray = (sum(c[k] for c in totals) for k in ("unique","ambiguous","gray"))
            results.append((h,index,motif,n,len(xx),unique+ambiguous,
                            (unique+ambiguous)/len(xx),unique,ambiguous,gray))
    assert panels
    return {"alleles.tsv": results, "positions.tsv": sites, "haplotypes.tsv": panels}
