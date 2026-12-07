"""Check public P041 community-level matrix colors against all visually transcribed printed values."""
import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from PIL import Image

# Matrices are in publication order (rows from the top, columns from the left).
A=[[1,.02837,.37731],[.00995,9.8e-7],[.00042]]
B=[[],[.788],[.549,.031],[-1.278,-1.711,-1.811],[.74,.293,.268,2.499],[-7.056,-7.684,-7.89,-6.601,-8.623]]
C=[[None,7.114,-12.92,45.896,30.58,50.969],[14.149,None,-15.602,46.847,30.05,50.34],[44.324,39.145,None,48.92,29.786,52.315],
   [60.393,57.442,24.335,None,32.106,52.561],[62.674,60.504,30.586,56.049,None,57.248],[60.079,56.725,23.604,48.457,30.364,None]]


def matrix(img,values,origin,spacing,criterion):
    counts=Counter();width,height=img.size
    for row,entries in enumerate(values):
        for col,value in enumerate(entries):
            if value is None:continue
            # Pixel centers from original PMC JPEG axes; move up in the cell to avoid its black number.
            x=round((origin[0]+col*spacing[0])*width/708)
            y=round((origin[1]+row*spacing[1]-spacing[1]*.25)*height/563)
            r,g,b=img.getpixel((x,y))
            if r>170 and g<80 and b<80:observed=True
            elif g>120 and r<120 and b<120:observed=False
            else:raise ValueError("Unclassified source pixel at "+str((x,y,r,g,b)))
            if observed!=criterion(value):raise ValueError("Printed number/colored threshold mismatch")
            counts["matched"]+=1;counts["significant"]+=observed
    return dict(counts)


def run(inputs):
    sources=[]
    for path in inputs:
        with Image.open(path) as image:
            image=image.convert("RGB")
            sources.append(dict(sha256=sha256(path.read_bytes()).hexdigest(),pixel_dimensions=image.size,
              a_adjusted_rank_test=matrix(image,A,(90,43),(48.5,49.4),lambda p:p<.05),
              b_pairwise_F4_Z=matrix(image,B,(442,33),(31.7,32.9),lambda z:abs(z)>3),
              c_directed_F3_Z=matrix(image,C,(74.7,309.5),(31.7,35.3),lambda z:z< -3)))
    return dict(status="PASS",article="10.1038/s41586-023-06831-w",figure="Extended Data Figure 8. Publisher PDF page 21, and its separately released PMC JPEG",
               independent_sources=sources, named_communities_or_subgroups=6,
               biological_scope="The panels publish group-level Z scores and adjusted P values. The author-specified signs and thresholds reproduce the significance colors. The historical individual-level matrix for Extended Data Figure 2b and the underlying governed genotypes were not obtained.",
               x_y_order="Bathurst, Melville, Tiwi_Outlier, Galiwin'ku, Yarrabah, Titjikala",f3_distinct_ordered_comparisons=30,f4_unordered_comparisons=15,
               f3_significant_range=[-15.602,-12.92],f4_significant_range=[-8.623,-6.601])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("pictures",nargs=2,type=Path);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.write_bytes((json.dumps(run(a.pictures),indent=2)+"\n").encode())
