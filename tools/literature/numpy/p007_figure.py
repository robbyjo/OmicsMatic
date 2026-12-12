"""Read the calibrated age-conversion lines in P007 Extended Data Fig. 10g from the deposited PDF."""
import argparse
import csv
import hashlib
import io
import itertools
import json
from pathlib import Path

import numpy as np
import pymupdf
from PIL import Image


PDF_SHA = "93216e7a69d0d7ebe7b00a3d54fffec2717f77e37f91cd135104b63fa2abf6e5"


def tick_centers(pixels, offset):
    positions = np.flatnonzero((pixels < 150).all(axis=1)) + offset
    groups = np.split(positions, np.flatnonzero(np.diff(positions) != 1) + 1)
    if len(groups) != 2 or any(len(g) not in (1, 2, 3, 4) for g in groups):
        raise ValueError("The two labeled tick marks could not be located.")
    return tuple(float(np.median(g)) for g in groups)


def lines(rgb, columns, lower_y, upper_y, ticks, endpoint):
    x0, x80, y0, y80 = ticks
    ys = np.arange(lower_y,upper_y)
    ages = (columns-x0)*80/(x80-x0)
    heights = (y0-ys)*80/(y0-y80)
    ratio = heights[:,None]/ages[None,:]
    pixels = rgb[ys[:,None], columns].astype(float)
    red,green,blue = np.moveaxis(pixels,-1,0)
    intensity = pixels.mean(-1)
    # Color separates the two blue primates from orange and black. Broad bands around
    # their visually identified traces separate the two black lines and the shades of blue.
    bands = {
        "Human": (.97, 1.03, (intensity<120)&(np.abs(blue-red)<20)),
        "Chimpanzee": ((.72 if endpoint else .755), (.82 if endpoint else .81), (blue-red>30)&(intensity<195)),
        "Bonobo": ((.633 if endpoint else .653), (.715 if endpoint else .683), (blue-red>12)&(intensity<212)),
        "Gorilla": ((.61 if endpoint else .62), (.68 if endpoint else .667), (intensity<135)&(np.abs(blue-red)<12)),
        "Orangutan": ((.66 if endpoint else .67), (.79 if endpoint else .745), (red-blue>40)&(intensity<225))
    }
    result = {}
    for name,(low,high,color) in bands.items():
        mask = (ratio>low)&(ratio<high)&color
        if endpoint:
            at = 0
            runs = []
            for present, group in itertools.groupby(mask.any(axis=0)):
                n = sum(1 for _ in group)
                if present and n >= 25:
                    runs.append([float(ages[at]),float(ages[at+n-1])])
                at += n
            if len(runs) != 1:
                raise ValueError("Ambiguous solid segment for " + name)
            result[name] = runs[0]
        else:
            points = []
            for i, age in enumerate(ages):
                colored = np.flatnonzero(mask[:,i])
                if len(colored) and np.ptp(colored)<12:
                    points.append((age, float(np.mean(heights[colored]))))
            if len(points)<175:
                raise ValueError("Insufficient age-line center columns for " + name)
            result[name] = np.asarray(points)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    if hashlib.sha256(args.pdf.read_bytes()).hexdigest()!=PDF_SHA:
        raise ValueError("The calibrated PDF differs from the source release.")
    args.out.mkdir(parents=True,exist_ok=False)
    with pymupdf.open(args.pdf) as doc:
        page = doc[31]
        images = page.get_images(full=True)
        if len(images)!=1 or tuple(images[0][2:4])!=(4504,5433):
            raise ValueError("Expected original figure image on PDF page 32.")
        raw = doc.extract_image(images[0][0])["image"]
    rgb = np.asarray(Image.open(io.BytesIO(raw)).convert("RGB"))
    x0,x80 = tick_centers(rgb[4010,3160:4300],3160)
    y80,y0 = tick_centers(rgb[2870:4010,3186],2870)
    ticks=(x0,x80,y0,y80)
    fitted=lines(rgb,np.arange(3650,4141),2920,3900,ticks,False)
    endpoints=lines(rgb,np.arange(3382,4150),2900,3915,ticks,True)
    records={}
    with (args.out/"centers.tsv").open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n");writer.writerow(("species","human_age","species_age"))
        for name, points in fitted.items():
            m,a=np.polyfit(points[:,0],points[:,1],1)
            delta=np.abs(points[:,0]*m+a-points[:,1])
            records[name]=dict(slope=float(m),intercept=float(a),raster_columns=len(points),
                maximum_vertical_residual_years=float(delta.max()),percentile95_vertical_residual_years=float(np.quantile(delta,.95)),
                human_age_span=list(map(float,[points[:,0].min(),points[:,0].max()])),
                end_of_contiguous_solid_trace_human_years=endpoints[name][1] if name!="Human" else None)
            writer.writerows((name,x,y) for x,y in points)
    report=dict(panel="Extended Data Fig. 10g",pdf_sha256=PDF_SHA,pdf_page=32,figure_pixels=[4504,5433],
        ticks_pixels=dict(x0=x0,x80=x80,y0=y0,y80=y80),species=records,
        precision="Raster center estimates. Line width, antialiasing and gaps limit slope, intercept and endpoint precision.")
    (args.out/"figure.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
