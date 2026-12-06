"""Read the published rank-one apoB100 PAE image against each panel's own 0–30 Å color bar."""
import argparse
import json
from pathlib import Path

import numpy as np
import pymupdf
from scipy.spatial import cKDTree


def compare(pdf):
    with pymupdf.open(pdf) as doc:
        image = doc[14].get_image_info(xrefs=True)
        assert len(image)==1 and (image[0]["width"],image[0]["height"])==(4066,5421)
        pix = pymupdf.Pixmap(doc,image[0]["xref"])
        rgb = np.frombuffer(pix.samples,dtype=np.uint8).reshape(pix.h,pix.w,pix.n)[:,:,:3]
    rows = []
    # Inclusive bounds on the matrix interior and on its calibrated color strip, in original raster pixels.
    for fragment, (x0,x1,y0,y1,bar_x) in enumerate([(339,1044,4547,5252,1111),
                (1725,2438,4548,5260,2506),(3046,3755,4546,5256,3822)], 1):
        calibration = np.median(rgb[y0:y1+1,bar_x-2:bar_x+3],axis=1)
        assert calibration[3,0]>calibration[3,2]+35 and calibration[-4,2]>calibration[-4,0]+35
        nearest = cKDTree(calibration)
        def points(lo,hi):
            return np.rint(lo+(np.arange(181)+0.5)/181*(hi-lo+1)-0.5).astype(int)
        x,y = points(x0,x1),points(y0,y1)
        sampled = rgb[y[:,None],x[None,:]].astype(float)
        color_error,palette_row = nearest.query(sampled)
        score = 30*(1-palette_row/(len(calibration)-1))
        row,col = np.indices(score.shape)
        good = color_error<30
        close = np.median(score[good & (abs(row-col)<=1)])
        distant = np.median(score[good & (abs(row-col)>=91)])
        assert good.mean()>.95 and close<distant
        rows.append(dict(fragment=fragment,matrix_pixel_bounds_inclusive=[x0,x1,y0,y1],
                         colorbar_x=bar_x,sampled_pixels=int(score.size),
                         color_matched_pixels=int(good.sum()),median_color_distance_RGB=float(np.median(color_error)),
                         median_near_diagonal_angstrom=float(close),median_distant_angstrom=float(distant)))
    return dict(status="PASS",source="P028 Extended Data Figure 5d",rank_shown=1,
                score_scale_angstrom=[0,30],grid_per_axis=181,results=rows,
                scope="Raster estimates for the printed rank-one panels. Near-diagonal samples are within one grid cell of the diagonal. Distant samples span at least one half matrix. Each matrix was calibrated against its adjacent colorbar, accepting Euclidean RGB error below 30. The paper selected the less compact of the two highest-ranking fragments and does not specify the selected rank per fragment.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("pdf",type=Path)
    ap.add_argument("out",type=Path)
    args=ap.parse_args()
    args.out.write_text(json.dumps(compare(args.pdf),indent=2)+"\n")
