"""Measure the five published P175 heatmaps against their released r-squared matrices."""
import argparse
import json
import subprocess
import tempfile
from pathlib import Path
import numpy as np
from PIL import Image
from study_matrices import matrix

# Source image identifiers and search rectangles from visual inspection.
PANELS = [
 ("Fig. 3A","article.pdf",8,4,0,1006,305,"BRCA1_genotyping"),
 ("Fig. S9A","supplement.pdf",13,0,0,1120,790,"BRCA2_genotyping"),
 ("Fig. S9B","supplement.pdf",13,0,1185,2272,785,"BRCA2_wgs_1487"),
 ("Fig. S10A","supplement.pdf",14,0,0,731,466,"MLH1_genotyping"),
 ("Fig. S10B","supplement.pdf",14,1,0,704,462,"MLH1_wgs_1487"),
]


def geometry(image,left,right,start):
    red,green,blue=image[:,left:right,:].transpose(2,0,1)
    colored=(red>140)&(green-blue>7)&(red-blue>7)
    widths=colored.sum(axis=1)
    peak=widths[start:].max()
    top=next(y for y in range(start,len(image)) if widths[y]>=peak/2)
    bottom=int(np.flatnonzero(widths[start:]>1)[-1]+start)
    height=bottom-top
    # Estimate triangle edges from pixels alone. Omit the vertices when fitting.
    yrows=np.arange(top+int(.1*height),top+int(.9*height),2)
    bounds=[]
    for y in yrows:
        xs=np.flatnonzero(colored[y])+left
        bounds.append((min(xs),max(xs)))
    l,r=np.polyfit(yrows,bounds,1).T
    if l[0]<=0 or r[0]>=0:
        raise ValueError("Downward triangle unavailable")
    return float(np.polyval(l,top)),float(np.polyval(r,top)),top,float((r[1]-l[1])/(l[0]-r[0]))


def inspect(refs,pdfimages,work):
    results={}
    for label,doc,page,number,left,right,start,prefix in PANELS:
        page_prefix=work/(doc.split(".")[0]+"-"+str(page))
        png=work/(page_prefix.name+"-%03d.png"%number)
        if not png.exists():
            subprocess.run([pdfimages,"-f",str(page),"-l",str(page),"-png",str(refs/doc),str(page_prefix)],check=True)
        with Image.open(png) as img:
            pixels=np.array(img.convert("RGB"),dtype=np.int16)
        xmin,xmax,top,tip=geometry(pixels,left,right,start)
        source,=refs.glob(prefix+"*LDmtx.csv")
        names,cells=matrix(source)
        n=len(names)
        i,j=np.triu_indices(n,1)
        x=np.rint(xmin+(i+j+1)*(xmax-xmin)/(2*n)).astype(int)
        y=np.rint(top+(j-i)*(tip-top)/n).astype(int)
        r2=np.array(cells,dtype=float)[i,j]
        green=pixels[y,x,1]
        valid=np.isfinite(r2)
        low=valid&(r2<.1)
        high=valid&(r2>.5)
        if not low.any() or not high.any():
            raise ValueError("Both empirical LD strata are required")
        results[label]=dict(source=doc,pdf_page=page,embedded_image=number,reference_matrix=source.name,
                            marker_count=n,source_image_pixels=[pixels.shape[1],pixels.shape[0]],
                            estimated_left_x=xmin,estimated_right_x=xmax,grid_top_y=top,estimated_tip_y=tip,
                            finite_cell_centers=int(valid.sum()),missing_pairs_omitted=int((~valid).sum()),
                            low_r2_cells=int(low.sum()),high_r2_cells=int(high.sum()),
                            median_green_low=float(np.median(green[low])),median_green_high=float(np.median(green[high])),
                            pearson_r2_vs_green=float(np.corrcoef(r2[valid],green[valid])[0,1]))
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--pdfimages",default="pdfimages")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    with tempfile.TemporaryDirectory(dir=args.out.parent) as temp:
        panels=inspect(args.refs,args.pdfimages,Path(temp))
    record=dict(panels=panels,measure="Green-channel intensity at the nearest pixel to each finite pair center. Lower green is darker along the published pale-yellow to red scale.",
                strata="Low r-squared <0.1 and high r-squared >0.5. Correlation uses all finite pairs.",
                scope="Published panel geometry and directional color agreement. Compression and limited resolution preclude exact numerical recovery from the figures.")
    with args.out.open("x") as out:
        json.dump(record,out,indent=2,allow_nan=False);out.write("\n")
    for k,v in panels.items():
        print(k,v["finite_cell_centers"],v["pearson_r2_vs_green"])
