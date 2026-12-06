"""Validate the four P126 Figure 6a inset bars against the original PDF raster and Roadmap BEDs."""
import argparse
import io
import itertools
import json
from pathlib import Path

import numpy as np
from PIL import Image
import pymupdf
import pysam


def compare(refs):
    pdf=pymupdf.open(refs/"P126.pdf")
    image=pdf[20].get_image_info(xrefs=True)[0]
    a=np.array(Image.open(io.BytesIO(pdf.extract_image(image["xref"])["image"])).convert("RGB")).astype(int)
    assert a.shape[:2]==(2721,1831)
    rows=[]
    start,end=128322547,128323747
    for eid,y in [("E026",1605),("E049",1646),("E025",1685),("E023",1728)]:
        rgb=a[y,285:430]
        gold=(rgb[:,0]>230)&(rgb[:,1]>145)&(rgb[:,2]<130)
        lime=(rgb[:,0]>100)&(rgb[:,0]<235)&(rgb[:,1]>155)&(rgb[:,2]<140)
        raw=np.where(gold,"gold",np.where(lime,"lime","missing"))
        span=np.where(raw!="missing")[0]
        colors=raw[span.min():span.max()+1]
        assert all(colors!="missing")
        runs=[(key,len(list(block))) for key,block in itertools.groupby(colors)]
        source=[]
        with pysam.TabixFile(str(next(refs.glob(f"{eid}*stateno.bed.gz")))) as index:
            for line in index.fetch("chr7",start,end):
                _,s,e,code=line.split("\t")
                color="gold" if code in {"13","14","15"} else "lime" if code in {"9","10","11","12"} else code
                length=min(int(e),end)-max(int(s),start)
                if source and source[-1][0]==color:
                    source[-1]=(color,source[-1][1]+length)
                else: source.append((color,length))
        assert [x[0] for x in runs]==[x[0] for x in source]
        printed=np.cumsum([x[1] for x in runs])
        predicted=np.cumsum([x[1] for x in source])*len(colors)/(end-start)
        error=float(np.max(abs(printed-predicted)))
        assert error<=1
        rows.append(dict(epigenome=eid,raster_y=y,visible_pixels=len(colors),printed_color_runs=runs,
                         source_runs_bp=source,max_boundary_error_pixels=error))
    return dict(status="PASS",page=21,assembly="hg38",interval_bed=["chr7",start,end],rows=rows,
        calibration="The inset width follows the figure's 10 kb scale. Placing its E049 lime-to-gold transition at two-thirds on the 200 bp Roadmap lattice identifies the 1,200 bp interval. Three other labelled bars independently test the inference. The SNP is within the inferred interval.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs",type=Path)
    parser.add_argument("out",type=Path)
    a=parser.parse_args()
    a.out.write_text(json.dumps(compare(a.refs),indent=2)+"\n")
