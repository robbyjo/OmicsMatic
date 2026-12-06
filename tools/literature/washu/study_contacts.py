"""Compare complete native matrix windows with hictk and scores visible in Figure 5."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess

import hictkpy
import numpy as np
from PIL import Image
import pymupdf
from scipy.stats import spearmanr

FIGURES=[("5b","chr12",112974640,113249925,4),("5c","chr18",62993557,63447650,5),
         ("5d","chr9",36520268,37655536,8)]


def figure_mask(pdf,number):
    doc=pymupdf.open(pdf)
    image=next(r for r in doc[7].get_image_info(xrefs=True) if r["number"]==number)
    a=np.array(Image.open(io.BytesIO(doc.extract_image(image["xref"])["image"])).convert("RGB")).astype(float)
    red=(a[:,:,0]-a[:,:,1]>28)&(a[:,:,0]-a[:,:,2]>28)
    rows=red.sum(axis=1)
    baseline=int(np.argmax(rows[:int(.6*len(rows))]))
    ends=np.where(red[baseline])[0]
    left,right=int(ends[0]),int(ends[-1])
    center=(left+right)//2
    # The top of a low-count triangle is nearly white, especially in panel 5d.
    faint=(a[:,:,0]-a[:,:,1]>2)&(a[:,:,0]-a[:,:,2]>2)
    runs=np.where(faint[:baseline+1,max(0,center-8):center+9].any(axis=1))[0]
    apex=int(runs[0])
    return a,dict(width=a.shape[1],height=a.shape[0],baseline=baseline,apex=apex,left=left,right=right)


def oracle(path,chrom,lo,hi,bin_size,norm):
    matrix=hictkpy.File(str(path),bin_size)
    key=chrom if chrom in matrix.chromosomes() else chrom.removeprefix("chr")
    region=f"{key}:{lo}-{hi}"
    return {(pixel.start1,pixel.start2):pixel.count for pixel in matrix.fetch(region,normalization=norm,count_type="float64",join=True)
            if lo<=pixel.start1<hi and lo<=pixel.start2<hi and np.isfinite(pixel.count)}


def figure_scores(data,lo,hi,width,a,bounds):
    measured=[]
    reconstructed=[]
    H=bounds["baseline"]-bounds["apex"]
    W=bounds["right"]-bounds["left"]
    for (s,t),count in data.items():
        # Centre of each diamond. Omit diagonal, axes, and outer edge bin centres.
        if t-s<2*width or s<lo+width or t>hi-2*width:
            continue
        x=round(bounds["left"]+W*((s+t+width)/2-lo)/(hi-lo))
        y=round(bounds["baseline"]-H*(t-s)/(hi-lo))
        if y<0 or not 0<=x<a.shape[1]:
            continue
        pix=a[y,x]
        measured.append((pix[0]-pix[1])/255)
        reconstructed.append(np.clip((count-10)/190,0,1))
    if len(set(reconstructed))<2 or len(set(measured))<2:
        return dict(observations=len(measured),spearman=None)
    return dict(observations=len(measured),spearman=float(spearmanr(measured,reconstructed).statistic))


def run(refs,out,jar,figures_only=False,case=None,native_only=False):
    out.mkdir(parents=True,exist_ok=False)
    rows=[]
    regional=[]
    for name,chrom,pos,end,number in FIGURES+[
            ("GSE63525","chr9",36950001,37450000,None),("GSE80820","chr9",36950001,37450000,None)]:
        if case is not None and case!=name:
            continue
        genome="hg38" if number else "hg19"
        path=refs/({"GSE63525":"GSE63525_GM12878_insitu_DpnII_combined.hic","GSE80820":"GSE80820_HiChIP_GM_cohesin.hic"}.get(name,"4DNFI1UEG1HD.hic"))
        lo=pos-1
        if number and not native_only:
            a,geometry=figure_mask(refs/"P089.pdf",number)
        for width in ([1000,2000,5000,10000] if number and not native_only else [5000]):
            for norm in ["NONE","KR"]:
                expected=oracle(path,chrom,lo,end,width,norm)
                if number and not native_only:
                    regional.append(dict(panel=name,source=path.name,bin_size=width,normalization=norm,pixel_geometry=geometry,
                                         **figure_scores(expected,lo,end,width,a,geometry)))
                if width!=5000 or figures_only:
                    continue
                dest=out/f"{name}-{norm}"
                subprocess.run(["java","-Xmx4g","-jar",str(jar),"washu","contacts","--genome",genome,"--hic",str(path),
                                "--region",f"{chrom}:{pos}-{end}","--bin-size",str(width),"--normalization",norm,"--out",str(dest)],check=True)
                native={}
                with next(dest.rglob("contacts.tsv")).open() as handle:
                    for r in csv.DictReader(handle,delimiter="\t"):
                        pair=(int(r["start1"]),int(r["start2"]))
                        assert pair not in native and r["chrom1"]==r["chrom2"]==chrom
                        assert tuple(int(r[k]) for k in ("end1","end2"))==tuple(c+width for c in pair)
                        native[pair]=float(r["score"])
                fallback=False
                if not expected and native and norm!="NONE":
                    actual=next(dest.rglob("manifest.yaml")).read_text()
                    if "normalization_applied: NONE" not in actual and 'normalization_applied: "NONE"' not in actual:
                        raise ValueError("Independent empty normalized data differs from native finite records")
                    expected=oracle(path,chrom,lo,end,width,"NONE")
                    fallback=True
                assert expected.keys()==native.keys()
                err=max((abs(native[k]-expected[k]) for k in native),default=0.)
                rel=max((abs(native[k]-expected[k])/max(abs(native[k]),1) for k in native),default=0.)
                assert rel<1e-5
                rows.append(dict(view=name,genome=genome,source=path.name,window=f"{chrom}:{pos}-{end}",
                                 normalization=norm,bin_size=width,contact_rows=len(native),all_keys_equal=True,
                                 max_abs_difference=err,max_relative_difference=rel,all_scores_within_tolerance=True,
                                 source_fallback_to_raw_counts=fallback))
    with jar.open("rb") as handle:
        package=hashlib.file_digest(handle,"sha256").hexdigest()
    result=dict(status="PASS",jar_sha256=package,original_scorer="hictkpy 1.3.0",contacts=rows,
                figure_calibration=regional,score_range=[10,200],historic_normalization_and_resolution_reported=False,
                figure_scope="Association of published raster intensities with candidate source maps. Atlas normalization and author session were not filed. The two GEO controls concern separate hg19 bait-selection source experiments.")
    (out/"aggregate.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ["refs","out","jar"]:
        ap.add_argument(key,type=Path)
    ap.add_argument("--figures-only",action="store_true",help="Evaluate independent source matrix versus published rasters without a native invocation.")
    ap.add_argument("--native-only",action="store_true",help="Compare only the two released-matrix 5 kb normalization controls.")
    ap.add_argument("--case",choices=["5b","5c","5d","GSE63525","GSE80820"],help="Run a single independent source window.")
    args=ap.parse_args()
    run(args.refs.resolve(),args.out.resolve(),args.jar.resolve(),args.figures_only,args.case,args.native_only)
