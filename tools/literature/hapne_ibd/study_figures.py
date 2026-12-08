"""Digitize the four published P180 HapNe-IBD curves and adjacent IBD box plots."""
import argparse,csv,hashlib,itertools,json
from pathlib import Path
import numpy as np
from PIL import Image

# x at generations 0 and 100, vertical plot bounds, labeled y tick centers and their haploid Ne.
PANELS={
 "Western":(163,536,25,213,[205.5,168,132.5,96.5,63],[600000,620000,640000,660000,680000]),
 "Central":(818,1191,33,221,[216,189,162.5,137.5,112.5,87,64,41],[330000,340000,350000,360000,370000,380000,390000,400000]),
 "Sasun":(178,551,433,613,[586,555.5,526,497.5,469.5,442],[155000,160000,165000,170000,175000,180000]),
 "Eastern":(822,1195,420,609,[584.5,552.5,520.5,489,458.5,429],[340000,350000,360000,370000,380000,390000]),
}


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def read(root):
    s15=np.asarray(Image.open(root/"S15.png").convert("RGB")).astype(int)
    s14=np.asarray(Image.open(root/"S14.png").convert("RGB")).astype(int)
    assert s15.shape==(727,1269,3) and s14.shape==(1500,1800,3)
    rows=[];summary={}
    for g,(x0,x100,lo,hi,yt,ne) in PANELS.items():
        slope,intercept=np.polyfit(yt,np.log(ne),1)
        def val(y):return float(np.exp(y*slope+intercept))
        residual=float(max(abs((np.log(ne)-intercept)/slope-yt)))
        assert residual<.7
        for t in range(1,101):
            x=max(round(x0+2*(x100-x0)/100),min(x100-1,round(x0+t*(x100-x0)/100)))
            col=s15[lo:hi,x];blue=col[:,2]-col[:,0]
            band=np.flatnonzero(blue>=21);center=np.flatnonzero(blue>=130)
            assert 1<=len(center)<=3 and len(band)>95,(g,t,len(center),len(band))
            y=lo+float(np.mean(center))
            rows.append(dict(group=g,generation=t,lower_95_approx=val(lo+band[-1]+.5),center_approx=val(y),
                             upper_95_approx=val(lo+band[0]-.5)))
        group=[r for r in rows if r["group"]==g]
        summary[g]=dict(at_generation_50=group[49],minimum_center=min(r["center_approx"] for r in group),
                        maximum_center=max(r["center_approx"] for r in group),max_tick_error_pixels=residual,
                        one_pixel_ne_at_center=max(abs(val(y+1)-val(y)),abs(val(y-1)-val(y))))
    ytc=[1310.5,1019.5,728.5,437.5,147]
    fit=np.polyfit(ytc,[3,4,5,6,7],1)
    boxes={}
    for g,x in {"Central":405,"Eastern":796,"Sasun":1190,"Western":1582}.items():
        idx=np.flatnonzero(s14[30:1350,x].max(axis=1)<90)+30
        strips=[[h[1] for h in v] for _,v in itertools.groupby(enumerate(idx),lambda a:a[1]-a[0])]
        assert len(strips)==3
        q=[float(np.polyval(fit,np.mean(v))) for v in strips]
        boxes[g]=dict(median_cm=q[1],lower_box_cm=q[2],upper_box_cm=q[0])
    with (root/"STUDY-FIGURE-S15.tsv").open("w") as f:
        w=csv.DictWriter(f,rows[0],delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rows)
    res=dict(status="PASS",source="PMC11739871.1/mmc1.pdf",source_sha256=sha(root/"mmc1.pdf"),
       S14=dict(pdf_page=15,embedded_image_sha256=sha(root/"S14.png"),boxes=boxes,
                scope="Read horizontal box boundaries and median from the raster; the caption calls error bars standard errors. Individual observations and averaging units were not released."),
       S15=dict(pdf_page=16,embedded_image_sha256=sha(root/"S15.png"),groups=summary,
                units="Haploid effective population size, 100 generations, separate logarithmic y-axis calibration per group. The first and last generations use the nearest interior colored pixel.",
                central_line="The caption calls the blue line the MLE. The archived plot function plots Q0.5 and shades Q0.25 to Q0.75 and Q0.025 to Q0.975. Original numeric arrays and the authors' plotting script were unavailable."))
    (root/"STUDY-FIGURES.json").write_text(json.dumps(res,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path)
    p.add_argument("--extract",action="store_true",help="Extract two source images from the original supplementary PDF using PyMuPDF")
    a=p.parse_args()
    if a.extract:
        import fitz
        with fitz.open(a.root/"mmc1.pdf") as d:
            for n in (14,15):
                imgs=d[n].get_images(full=True);assert len(imgs)==1
                im=d.extract_image(imgs[0][0]);assert im["ext"]=="png"
                (a.root/f"S{n}.png").write_bytes(im["image"])
    read(a.root)
