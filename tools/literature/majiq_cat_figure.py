"""Digitize the 30 markers in AJHG Figure S10 and join the Java estimates by tissue name.

Usage: python majiq_cat_figure.py mmc1.pdf tissue-cat.tsv NEW_COMPARISON.tsv
Requires pypdf and Pillow. Accepts a one-page extraction of S10 or the complete supplement.
"""
import csv
import hashlib
import statistics
import sys
from pathlib import Path
from pypdf import PdfReader

TISSUES = ["Putamen (basal ganglia)","Substantia nigra","Spinal cord (cervical c-1)","Hypothalamus",
           "Hippocampus","Amygdala","Fetal Cortex","Cortex","Cerebellum","Fetal Cerebellum"]


def main():
    pages=PdfReader(sys.argv[1]).pages
    page=pages[0] if len(pages)==1 else pages[10]
    raster,=[x.image.convert("RGB") for x in page.images if x.image.size==(434,326)]
    if hashlib.sha256(raster.tobytes()).hexdigest()!="5ad87a85f995da6e63aa8efde0c4f54a31381b3e38a30526d4ca6c207522c824":
        raise ValueError("The embedded Figure S10 raster differs from the verified version.")
    with Path(sys.argv[2]).open() as src:
        native={(r["tissue"],r["accessible_tissue"]):float(r["percent_inadequate"]) for r in csv.DictReader(src,delimiter="\t")}
    colors={"Cells - Cultured fibroblasts":lambda r,g,b:r>210 and r-g>50 and g-b>50,
            "Cells - EBV-transformed lymphocytes":lambda r,g,b:b>145 and b-g>70 and b-r>35,
            "Whole Blood":lambda r,g,b:g>115 and g-r>70 and g-b>70}
    # Calibrate against the six labeled black ticks (10 through 60 percent).
    ticks=[]
    for center in [75,145,215,286,356,426]:
        ink=[(x,255-statistics.mean(raster.getpixel((x,325)))) for x in range(center-2,center+3)]
        ticks.append(sum(x*w for x,w in ink)/sum(w for x,w in ink))
    scale,offset=statistics.linear_regression(ticks,[10,20,30,40,50,60])
    with Path(sys.argv[3]).open("x",newline="") as dest:
        writer=csv.writer(dest,delimiter="\t",lineterminator="\n")
        writer.writerow(["tissue","accessible_tissue","digitized_percent","computed_percent","difference_percentage_points"])
        for cat,match in colors.items():
            bands=[]
            for y in range(320):
                pixels=[x for x in range(10,raster.width) if match(*raster.getpixel((x,y)))]
                if pixels:
                    if not bands or bands[-1][0]!=y-1: bands.append([y,[]])
                    bands[-1][0]=y
                    bands[-1][1].extend(pixels)
            if len(bands)!=10:raise ValueError("Expected ten clearly separated markers per color.")
            for label,(_,pixels) in zip(TISSUES,bands):
                tissue="Brain - "+label
                plotted=statistics.mean(pixels)*scale+offset
                value=native[tissue,cat]
                writer.writerow([tissue,cat,round(plotted,2),value,round(value-plotted,2)])


if __name__=="__main__":
    main()
