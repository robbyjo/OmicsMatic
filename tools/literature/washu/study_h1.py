"""Validate the complete source H1 SPIN and signed compartment tracks for the printed Fig. 7f viewport."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess

import numpy as np
from PIL import Image
import pymupdf
import pysam
from scipy.stats import spearmanr

LO,HI=20404582,58108703
NAMES=["Speckle","Interior_Act1","Interior_Act2","Interior_Act3","Near_Lm1","Near_Lm2","Interior_Repr1","Interior_Repr2","Lamina"]


def prepare(refs,out):
    out.mkdir(exist_ok=True,parents=True)
    doc=pymupdf.open(refs/"P003.pdf")
    page=doc[13]
    rects=sorted([d for d in page.get_drawings() if 413<d["rect"].y0<429 and 320<d["rect"].x0<447 and
                  d["fill"] and 3<d["rect"].width<3.4],key=lambda d:(round(d["rect"].x0/5),d["rect"].y0))
    assert len(rects)==len(NAMES)==9
    rgb=np.rint(np.array([d["fill"] for d in rects])*255).astype(int)
    palette={n:dict(name=n,color="#%02x%02x%02x"%tuple(color)) for n,color in zip(NAMES,rgb)}
    pca_palette={"positive":dict(name="Positive PC1",color="#222222"),"negative":dict(name="Negative PC1",color="#999999"),
                 "zero":dict(name="Zero PC1",color="#ffffff")}
    paths={"SPIN":out/"h1-spin.bed","PC1":out/"h1-pc1.bed","PC1 sign":out/"h1-sign.bed"}
    records={k:[] for k in paths}
    with gzip.open(refs/"4DNFI22FB8HD.bed.gz","rt") as source:
        for line in source:
            c,a,b,state,*_=line.split()
            assert state in palette
            records["SPIN"].append((c,int(a),int(b),state))
    with (refs/"4DNFIOUDCJRH.txt").open() as source:
        for line in source:
            c,a,b,value=line.split()[:4]
            x=float(value)
            records["PC1"].append((c,int(a),int(b),value))
            records["PC1 sign"].append((c,int(a),int(b),"negative" if x<0 else "positive" if x>0 else "zero"))
    for k,path in paths.items():
        records[k].sort(key=lambda r:(r[0],r[1],r[2]))
        path.write_text("".join("\t".join(map(str,z))+"\n" for z in records[k]))
        pysam.tabix_compress(str(path),str(path)+".gz",force=True)
        pysam.tabix_index(str(path)+".gz",preset="bed",force=True)
    hub=[dict(type="categorical",name="SPIN",url=paths["SPIN"].name+".gz",options=dict(category=palette)),
         dict(type="categorical",name="PC1 sign",url=paths["PC1 sign"].name+".gz",options=dict(category=pca_palette))]
    (out/"native.json").write_text(json.dumps(hub))
    (out/"browser.json").write_text(json.dumps([hub[0],dict(type="bedgraph",name="H1 compartment PC1",
        url=paths["PC1"].name+".gz",options=dict(color="#222222",color2="#999999"))]))
    return page,rgb,records


def run(refs,out,jar):
    page,palette,records=prepare(refs,out/"inputs")
    stage=out/"native"
    subprocess.run(["java","-jar",str(jar),"washu","states","--genome","hg38","--region",f"chr2:{LO+1}-{HI}",
                    "--tracks",str(out/"inputs/native.json"),"--track-root",str(out/"inputs"),"--out",str(stage)],check=True)
    actual=Counter()
    with next(stage.rglob("states.tsv")).open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            actual[(r["track"],int(r["feature_start"]),int(r["feature_end"]),r["state"])]+=1
    scoped={k:[(a,b,v) for c,a,b,v in rr if c=="chr2" and a<HI and b>LO] for k,rr in records.items()}
    expected=Counter((k,a,b,state) for k in ["SPIN","PC1 sign"] for a,b,state in scoped[k])
    assert actual==expected
    source_image=next(x for x in page.get_image_info(xrefs=True) if (x["width"],x["height"])==(968,394))
    image=np.array(Image.open(io.BytesIO(page.parent.extract_image(source_image["xref"])["image"])).convert("RGB")).astype(float)
    # Omit the printed frame. Each retained pixel column represents the centre of a genomic interval.
    cols=np.arange(4,964)
    genomic=LO+(cols-3+.5)*(HI-LO)/962
    estimated=np.array(NAMES)[((image[244,cols,None,:]-palette[None,:,:])**2).sum(axis=2).argmin(axis=1)]
    spin=np.array([next((s for a,b,s in scoped["SPIN"] if a<=x<b),"uncovered") for x in genomic])
    pc=np.array([next((float(s) for a,b,s in scoped["PC1"] if a<=x<b),np.nan) for x in genomic])
    up=(255-image[202:218,cols,:].mean(axis=2)).sum(axis=0)
    down=(255-image[219:229,cols,:].mean(axis=2)).sum(axis=0)
    height=up-down*2
    ok=np.isfinite(pc)&(pc!=0)
    called=spin!="uncovered"
    with jar.open("rb") as f: digest=hashlib.file_digest(f,"sha256").hexdigest()
    result=dict(status="PASS",jar_sha256=digest,source_accessions=dict(SPIN="4DNFI22FB8HD",compartment="4DNFIOUDCJRH"),
                region_bed=["chr2",LO,HI],native_equal_by_track={k:len(scoped[k]) for k in ["SPIN","PC1 sign"]},
                published_panel="Figure 7f, source PDF p. 14",plotted_pixel_columns=len(cols),spin_source_covered_columns=int(called.sum()),
                spin_matching_named_colors=int((estimated[called]==spin[called]).sum()),spin_palette="Original figure's nine labelled vector swatches. Source Near_Lm and Interior_Repr names map to the figure's Near_Lam and Interior_Rep.",
                compartment_nonzero_covered_columns=int(ok.sum()),compartment_same_sign=int(((height[ok]>0)==(pc[ok]>0)).sum()),
                compartment_rank_correlation=float(spearmanr(height[ok],pc[ok]).statistic),
                all_source_intervals_native_equal=True,comparison_scope="Unrounded published viewport. Compartment direction is the deposited numeric sign. Figure pixel matches are measured independently, with signal orientation and differing categories retained.")
    (out/"aggregate.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ["refs","out","jar"]: ap.add_argument(key,type=Path)
    a=ap.parse_args()
    run(a.refs.resolve(),a.out.resolve(),a.jar.resolve())
