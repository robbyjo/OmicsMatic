"""Compare measured Micro-C contact intensity with the original raster and arrowheads in P013 Fig. 4c."""
import argparse
import hashlib
import json
from pathlib import Path

import cooler
import fitz
import numpy as np
from scipy.stats import spearmanr

BASE=[122530505,122829920]
ORIGIN=118500000
# Page 7, PDF points. Detect the dark matrix borders in a 5x page rendering below.
CLIP=(338,128,564,223)


def frame(page):
    pix=page.get_pixmap(matrix=fitz.Matrix(5,5),clip=fitz.Rect(*CLIP))
    a=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,pix.n)
    mask=a[:,:,:3].max(axis=2)<80
    xx=np.where(mask[40:433,:].mean(axis=0)>.65)[0]
    yy=np.where(mask[:,36:525].mean(axis=1)>.8)[0]
    def centres(x):
        return [float(np.mean(z)) for z in np.split(x,np.flatnonzero(np.diff(x)>1)+1)]
    xs=centres(xx)
    ys=centres(yy)
    assert len(xs)==4 and len(ys)==3
    return [(CLIP[0]+(x+.5)/5,CLIP[0]+(z+.5)/5) for x,z in zip(xs[::2],xs[1::2])], [CLIP[1]+(y+.5)/5 for y in ys[-2:]]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["pdf","panel","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    d=fitz.open(a.pdf)
    page=d[6]
    assert "6:122530505–122829920" in page.get_text() and "Nanog" in page.get_text()
    xs,ys=frame(page)
    # Map the original embedded 1537 x 608 raster, before vector arrows and labels were overlaid.
    imgs=[q for q in page.get_image_info(xrefs=True) if q["width"]==1537 and q["height"]==608]
    assert len(imgs)==1
    obj=imgs[0]
    pix=fitz.Pixmap(d,obj["xref"])
    raster=np.frombuffer(pix.samples,np.uint8).reshape(pix.height,pix.width,pix.n)
    rect=fitz.Rect(obj["bbox"])
    coords=np.arange(122531000,122829000,1000)+500
    positions=(coords-BASE[0])/(BASE[1]-BASE[0])
    ypix=np.floor((ys[0]+(ys[1]-ys[0])*positions-rect.y0)*pix.height/rect.height).astype(int)
    ras=[]
    for xlo,xhi in xs:
        xpix=np.floor((xlo+(xhi-xlo)*positions-rect.x0)*pix.width/rect.width).astype(int)
        data=raster[ypix[:,None],xpix[None,:],:]
        ras.append(255-data[:,:,1].astype(float))
    matrices={}
    for sample in ["MEF","mESC"]:
        cap=cooler.Cooler(str(a.panel/sample/"source.mcool")+"::/resolutions/1000")
        hi=coords[-1]-ORIGIN+500
        lo=coords[0]-ORIGIN-500
        m=cap.matrix(balance=False).fetch(("chr6",int(lo),int(hi)))
        assert m.shape==ras[0].shape
        matrices[sample]=m
    # Hold genomic distance constant. Use the same upper triangle for both images and both source maps.
    correlations={}
    for label,v in zip(["early (MEFs)","final (iPSCs/ESCs)"],ras):
        correlations[label]={}
        for sample,m in matrices.items():
            r=[];weights=[];controls=[]
            for sep in range(2,101):
                left,right=np.diag(v,sep),np.diag(m,sep)
                if np.unique(left).size<2 or np.unique(right).size<2:continue
                r.append(spearmanr(left,right).statistic)
                controls.append(spearmanr(left,np.roll(right,len(right)//2)).statistic)
                weights.append(len(left))
            correlations[label][sample]={"distance_strata":len(r),"pixel_pairs":int(np.sum(weights)),
                     "weighted_mean_within_distance_spearman":float(np.average(r,weights=weights)),
                     "cyclic_half_diagonal_shift_control":float(np.average(controls,weights=weights))}
    assert correlations["early (MEFs)"]["MEF"]["weighted_mean_within_distance_spearman"]>correlations["early (MEFs)"]["mESC"]["weighted_mean_within_distance_spearman"]
    assert correlations["final (iPSCs/ESCs)"]["mESC"]["weighted_mean_within_distance_spearman"]>correlations["final (iPSCs/ESCs)"]["MEF"]["weighted_mean_within_distance_spearman"]
    arrows=[]
    for draw in page.get_drawings():
        r=draw['rect'];fill=draw['fill']
        if not (draw['type']=='f' and fill and max(fill)<.01 and 2.7<r.width<3 and 3.3<r.height<3.7 and 150<r.y0<177):continue
        x=(r.x0+r.x1)/2
        for ix,(xlo,xhi) in enumerate(xs):
            if xlo<x<xhi:
                xy=[BASE[0]+(x-xlo)/(xhi-xlo)*(BASE[1]-BASE[0]),BASE[0]+(r.y1-ys[0])/(ys[1]-ys[0])*(BASE[1]-BASE[0])]
                coords0=sorted(int(round(v)) for v in xy)
                arrows.append({"panel":["early","final"][ix],"pdf_point_tip":[x,r.y1],"approx_mm9_pair":coords0})
    assert len(arrows)==4
    report={"status":"PASS","figure":"P013 Figure 4c","source":"https://pmc-oa-opendata.s3.amazonaws.com/PMC11798873.1/PMC11798873.1.pdf",
        "pdf_sha256":hashlib.sha256(a.pdf.read_bytes()).hexdigest(),"pdf_page_one_based":7,
        "frame_x_pdf_points":xs,"frame_y_pdf_points":ys,"printed_mm9_chr6":BASE,
        "raster_sha256":hashlib.sha256(pix.samples).hexdigest(),"embedded_dimensions":[pix.width,pix.height],
        "source_map_bins":len(coords),"separations_bins":[2,100],"pixel_measure":"255 minus green channel of embedded heatmap at mm9 bin centres",
        "contact_measure":"raw deposited 1-kb contacts. Within-distance rank correlations condition on the genomic diagonal; independent shift control rotates each count diagonal halfway.",
        "panel_vs_source_correlations":correlations,"annotated_arrowheads":arrows,
        "limitations":"Arrowheads identify highlighted heatmap contacts graphically. Raster intensity is not a calibrated loop probability or a FitHiChIP q-value. The printed track and its drawings do not supply an original numerical BEDPE."}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
