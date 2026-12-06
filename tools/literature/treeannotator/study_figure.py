"""Measure only the four colored clade-age markers and time axis in the published P041 figure."""
import argparse
import hashlib
import json
from pathlib import Path
from statistics import mean, linear_regression, median
import pymupdf


def sha(data):
    return hashlib.sha256(data).hexdigest()


# These boxes surround the four colored rings visible in Extended Data Fig. 10.
# They exclude the tip-point markers and the population legend.
ROIS = [
    ("P3", "older", (0.40, 0.48, 0.28, 0.32), "magenta"),
    ("P3", "younger", (0.58, 0.66, 0.31, 0.35), "magenta"),
    ("N13", "single", (0.44, 0.51, 0.67, 0.72), "green"),
    ("Q2", "single", (0.50, 0.57, 0.76, 0.82), "cyan"),
]


def measure(pix):
    w,h = pix.width,pix.height
    data,stride,n = pix.samples,pix.stride,pix.n
    assert n==3

    def rgb(x,y):
        i=y*stride+x*n
        return data[i],data[i+1],data[i+2]

    def runs(items):
        groups=[]
        for x in items:
            if groups and groups[-1][-1]+1==x:
                groups[-1].append(x)
            else:
                groups.append([x])
        return groups

    # Pick the last row of the horizontal baseline; find the seven thin strokes below it.
    xs=range(int(w*.02),int(w*.965))
    baseline=[y for y in range(int(h*.935),int(h*.955)) if
              sum(max(rgb(x,y))<165 for x in xs)>0.91*len(xs)]
    if not baseline:
        raise ValueError("No continuous time axis")
    tick_rows=[]
    for y in range(max(baseline)+1,max(baseline)+max(3,round(h*.0025))+1):
        ticks=runs([x for x in xs if max(rgb(x,y))<180])
        if len(ticks)==7 and max(map(len,ticks))<=max(4,w*.004):
            tick_rows.append([mean(g) for g in ticks])
    assert tick_rows
    tick_x=[median(col) for col in zip(*tick_rows)]
    labels=list(range(60000,-1,-10000))
    slope,intercept=linear_regression(tick_x,labels)
    years=lambda x:slope*x+intercept
    error=max(abs(years(x)-y) for x,y in zip(tick_x,labels))
    assert error<150

    regions=[]
    for clade,which,(left,right,top,bottom),colour in ROIS:
        pixels=[]
        for y in range(int(top*h),int(bottom*h)):
            for x in range(int(left*w),int(right*w)):
                r,g,b=rgb(x,y)
                if colour=="magenta":
                    keep=min(r,b)-g>43
                elif colour=="green":
                    keep=g-r>45 and g-b>80
                else:
                    keep=b-r>49 and g-r>26 and b-g>11
                if keep:
                    pixels.append((x,y))
        assert len(pixels)>15, (clade,which,len(pixels))
        x1,x2=min(x for x,y in pixels),max(x for x,y in pixels)
        y1,y2=min(y for x,y in pixels),max(y for x,y in pixels)
        assert .65<(x2-x1)/(y2-y1)<1.5
        midpoint=(x1+x2)/2
        # Entire colored stroke, an additional half pixel for sampling and the maximum tick residual.
        uncertainty=abs(slope)*(x2-x1+1)/2+error
        regions.append(dict(lineage=clade,marker=which,x_pixel=midpoint,bounds_px=[x1,y1,x2,y2],
                       year_estimate=years(midpoint),digitization_half_width_years=uncertainty,
                       year_interval=[years(midpoint)-uncertainty,years(midpoint)+uncertainty]))
    return dict(width=w,height=h,tick_centres_x=tick_x,tick_labels_years=labels,years_per_pixel=slope,
                max_tick_residual_years=error,colored_markers=regions)


def compare(refs):
    article=refs/"P041.pdf"
    with pymupdf.open(article) as doc:
        page=doc[22]
        assert "Mitochondrial phylogenetics" in page.get_text() and len(page.get_images())==1
        original=doc.extract_image(page.get_images()[0][0])["image"]
    jpeg=(refs/"P041-Fig10.jpg").read_bytes()
    with pymupdf.open(refs/"P041-supp.pdf") as doc:
        text=" ".join(doc[24].get_text().split())
    assert all(s in text for s in ["30 million MCMC iterations","sampling every 1000th tree",
                                    "ESS values exceeded 200","maximum clade credibility tree (MCC)"])
    high,small=measure(pymupdf.Pixmap(original)),measure(pymupdf.Pixmap(jpeg))
    differences=[abs(a["year_estimate"]-b["year_estimate"]) for a,b in zip(high["colored_markers"],small["colored_markers"])]
    assert max(differences)<150
    assert all(v["year_interval"][1]<35000 for v in high["colored_markers"])
    assert all(v["year_interval"][1]<32000 for v in high["colored_markers"] if v["lineage"] in ("P3","N13"))
    return dict(status="PASS",paper="P041",figure="Extended Data Fig. 10",public_figure_only=True,
                historical_posterior_status="SKIP",historical_machine_readable_tree_available=False,
                scope="Digitization of four already published clade-age markers. Independent readings of the publisher PDF and PMC JPEG are compared. The intervals quantify print resolution only.",
                historical_methods=dict(BEAST="2.6.0",treeannotator_standalone_version=None,target="MCC",
                    chain_iterations=30000000,sample_every=1000,diagnostic="Tracer 1.7",effective_sample_size_criterion=">200",
                    treeannotator_burnin=None,node_height_policy=None),
                article_pdf_sha256=sha(article.read_bytes()),pdf_figure_image_sha256=sha(original),pmc_figure_jpeg_sha256=sha(jpeg),
                supplement_pdf_sha256=sha((refs/"P041-supp.pdf").read_bytes()),pdf_figure=high,pmc_figure=small,
                max_absolute_difference_between_image_estimates_years=max(differences),
                all_markers_within_35000_years=True,P3_and_N13_markers_within_32000_years=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    args.out.write_text(json.dumps(compare(args.refs),indent=2)+"\n")
