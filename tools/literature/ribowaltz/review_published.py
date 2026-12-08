"""Compare the original publication's four tables, 12 offset supplements, and plotted medians."""
import argparse
import csv
from pathlib import Path
import json
import statistics
import zipfile
import xml.etree.ElementTree as ET
import numpy as np
from PIL import Image
from itertools import groupby

W="{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
NAMES=["mouse-brain","HEK293","MCF7","mESC-RPL10","mESC-RPL22","yeast-Beaupere","yeast-Lareau"]
SCORE_NAMES=["yeast-Lareau","yeast-Beaupere","mouse-brain","mESC-RPL10","mESC-RPL22","HEK293","MCF7"]


def docx(path):
    with zipfile.ZipFile(path) as archive:
        doc=ET.fromstring(archive.read("word/document.xml"))
    return [["".join(x.text or "" for x in c.iter(W+"t")) for c in row.findall(W+"tc")] for row in doc.findall(".//"+W+"tr")][2:]


def fig4(path):
    im=np.array(Image.open(path).convert("RGB"))
    h,w=im.shape[:2]
    assert (w,h)==(4359,4404)
    def runs(x,ylo,yhi,color,lo,hi):
        col=im[:,round(x*w/495)]
        groups=[]
        for result,indices in groupby(range(ylo,yhi),lambda i:tuple(col[i])==color):
            indices=list(indices)
            if result and lo<=len(indices)<=hi:groups.append(float(np.mean(indices)))
        return np.array(groups)
    def axis(x,yrange,color,low,high,coords):
        grid=runs(x,*yrange,color,low,high)
        assert len(grid)==len(coords)
        coef=np.polyfit(grid,coords,1)
        assert np.max(np.abs(np.polyval(coef,grid)-coords))<.012
        return coef
    a=axis(62,(2100,3500),(235,235,235),5,6,[70,60,50,40,30,20])
    b=axis(324,(2100,3700),(235,235,235),5,6,[1,.9,.8,.7,.6,.5])
    result=[]
    for coef,x in [(a,75),(a,127),(a,181),(b,337),(b,388),(b,440)]:
        thick=runs(x,2100,3700,(51,51,51),10,13)
        assert len(thick)==1
        result.append(float(np.polyval(coef,thick)[0]))
    return result


def inspect(root):
    refs=root/"refs";data=ET.parse(refs/"paper.xml");tables=[]
    for t in data.findall(".//table-wrap"):
        tables.append([["".join(c.itertext()).strip() for c in tr if c.tag=="td"] for tr in t.findall(".//tr")][2:])
    offsets={};stats={}
    for idx,n in enumerate(NAMES):
        cmp=tables[0] if idx==0 else docx(refs/f"s{idx+13:03}.docx")
        off=tables[1] if idx==0 else docx(refs/f"s{idx+19:03}.docx")
        comp={int(f[0]):tuple(map(int,f[1:3])) for f in cmp}
        corrected={int(f[0]):tuple(map(int,f[4:6])) for f in off}
        assert len(comp)==len(cmp) and len(corrected)==len(off)
        common=set(comp)&set(corrected)
        temp=lambda v:None if v=="NA" else int(v)
        offsets[n]={int(f[0]):dict(read_percentage=float(f[1]),temporary5=temp(f[2]),temporary3=temp(f[3]),corrected5=int(f[4]),corrected3=int(f[5])) for f in off}
        stats[n]=dict(rows=len(off),comparison_rows=len(cmp),common_lengths=len(common),
                      shared_offsets_equal=sum(comp[k]==corrected[k] for k in common),
                      absent_from_three_tool_table=sorted(set(corrected)-set(comp)),absent_from_offset_table=sorted(set(comp)-set(corrected)),
                      changed_5prime=sum(v["temporary5"]!=v["corrected5"] for v in offsets[n].values() if v["temporary5"] is not None),
                      missing_temporary=sum(v["temporary5"] is None or v["temporary3"] is None for v in offsets[n].values()),
                      complementary_offsets=sum(a+b==k-1 for k,(a,b) in corrected.items()))
    scored={};medians=[]
    for name,rows in zip(["frame_zero_percent","TIS_accuracy"],tables[2:]):
        assert len(rows)==len(SCORE_NAMES)
        scored[name]={n:dict(zip(["riboWaltz","RiboProfiling","Plastid"],map(float,r[2:5]))) for n,r in zip(SCORE_NAMES,rows)}
        medians.extend(statistics.median(float(r[i]) for r in rows) for i in (2,3,4))
    fig=fig4(refs/"figure4.png")
    controls=[57.07,51.45,39.04,.84,.62,.71]
    (root/"published-offsets.json").write_text(json.dumps(offsets,indent=2)+"\n")
    out=dict(status="PASS_WITH_SOURCE_DISCREPANCIES",doi="10.1371/journal.pcbi.1006169",datasets=7,
             length_comparisons=stats,table3_and_table4_data=scored,order="riboWaltz, RiboProfiling, Plastid for frame-zero percentages; same order for TIS",
             published_prose_medians=controls,reconstructed_table_medians=medians,figure4_digitized_medians=fig,
             printed_tables_and_prose_equal=sum(abs(v-w)<1e-8 for v,w in zip(medians,controls)),
             figure_method="Original 4359x4404 raster. Linear axes fitted to six major grid centers per panel; the center of each box's dark horizontal median stroke was measured independently.")
    (root/"REVIEW-PUBLISHED.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("root",type=Path)
    inspect(ap.parse_args().root)
