"""Read the published aggregate forest plots for P107 Figures 25 and 43 and compare age-adjusted cohorts."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import NormalDist, mean

from pypdf import PdfReader

PDF_SHA="7f5086b82c8cb3562c88ddb192b4336a59cc010fdabadbefc7bd790be8bc88a7"
# Source panels were inspected at original resolution. Numeric strings are printed MAF and P,
# in the order Bonn, EADB, EADI (no Bonn estimate in e44). Each pair is adjusted/unadjusted for age.
PRINTED={
    25:{"locus":"HP1BP3","e43+e44":[("0.0803",".75",".61"),("0.0820",".21",".23"),("0.0894",".53",".36")],
        "e33":[("0.0816",".89",".47"),("0.0824",".25",".23"),("0.0819",".85",".73")],
        "e44":[("0.0829",".87",".87"),("0.0778",".67","1")],
        "meta":{"e43+e44":("0.0719","1.3e-08"),"e33":("0.0736",".17"),"e44":("0.0697",".72")}},
    43:{"locus":"DDHD1","e43+e44":[("0.3855",".37",".31"),("0.3673",".055",".053"),("0.3759",".023",".034")],
        "e33":[("0.3993",".013","7.5e-03"),("0.3722",".5",".56"),("0.3754",".22",".21")],
        "e44":[("0.3752",".67",".67"),("0.3772",".069",".047")],
        "meta":{"e43+e44":("0.3741","6.6e-09"),"e33":("0.3739",".042"),"e44":("0.3759",".051")}}}
# Visible x-axis tick labels, in their left-to-right order; top carrier axis labels are clipped.
TICKS={(25,"e33"):(544,[.5,1,1.5,2.5]),(25,"e44"):(792,[.5,1,1.5,2.5]),
       (43,"e33"):(544,[1,1.5]),(43,"e44"):(809,[.5,1,1.5,2.5])}
LONG=["ADSP","Bonn","Bonn_noage","EADB","EADB_noage","EADI","EADI_noage","FG","GERAD","GERAD_noage","GRACE","UKB","meta"]
SHORT=["ADSP","EADB","EADB_noage","EADI","EADI_noage","FG","GERAD","GERAD_noage","UKB","meta"]


def runs(xs):
    return [[v for _,v in group] for _,group in itertools.groupby(enumerate(xs),lambda t:t[1]-t[0])]


def extract(pdf,figure,info):
    page=pdf.pages[figure-9]
    images=page["/Resources"]["/XObject"]
    item,=list(images.values())
    item=item.get_object()
    width,height=item["/Width"],item["/Height"]
    data=item.get_data()
    if (width,height)!=(680,850) or len(data)!=width*height*3 or item["/ColorSpace"]!="/DeviceRGB":
        raise ValueError("Unexpected source image at Figure "+str(figure))
    # All MAF, odds ratio axis, markers and intervals on the published plot are grayscale.
    pix=lambda x,y:data[3*(y*width+x)]
    def chunks(y,lo,hi,limit):
        return runs([x for x in range(lo,hi) if pix(x,y)<limit])
    bands=runs([y for y in range(height) if any(pix(x,y)<128 for x in range(317,358))])
    bands=[round(mean(b)) for b in bands]
    short=SHORT.copy()
    if figure==25:
        short.remove("GERAD_noage")
    else:
        short.insert(-2,"GRACE")
    groups=[("e43+e44",LONG),("e33",LONG),("e44",short)]
    assert len(bands)==sum(len(names)+1 for _,names in groups)
    index=0
    blocks={}
    for stratum,names in groups:
        index+=1
        centers=bands[index:index+len(names)]
        index+=len(names)
        out={"printed_meta":{"MAF":info["meta"][stratum][0],"p":info["meta"][stratum][1]},"snptest_pairs":{}}
        selected=["EADB","EADI"] if stratum=="e44" else ["Bonn","EADB","EADI"]
        stamps=dict(zip(names,centers))
        for cohort,(maf,adj,unadj) in zip(selected,info[stratum]):
            out["snptest_pairs"][cohort]={"MAF":maf,"p_age_adjusted":adj,"p_without_age":unadj,
                                          "source_center_rows":[stamps[cohort],stamps[cohort+"_noage"]]}
        if (figure,stratum) not in TICKS:
            out["odds_ratio_digitization"]="Skipped. This top panel clips numeric axis labels."
            blocks[stratum]=out
            continue
        yaxis,labels=TICKS[figure,stratum]
        ticks=[mean(c) for c in chunks(yaxis,363,476,247)]
        if len(ticks)!=len(labels):
            raise ValueError("Unrecognized axis tick count")
        center=ticks[labels.index(1)]
        logx=[math.log(v) for v in labels]
        px_per_log=sum((x-center)*v for x,v in zip(ticks,logx))/sum(v*v for v in logx)
        if max(abs(center+px_per_log*v-x) for x,v in zip(ticks,logx))>.70:
            raise ValueError("Tick labels do not calibrate the log axis")
        estimates={}
        for name,y in zip(names,centers):
            bottom=range(y-2,y+3)
            dark=[x for x in range(363,476) if sum(pix(x,row)<55 for row in bottom)>=2]
            cores=[q for q in runs(dark) if 1<=len(q)<=7]
            if len(cores)!=1:
                raise ValueError("Ambiguous point marker: %s %s %s"%(figure,stratum,name))
            marker=mean(cores[0])
            segments=[v for row in bottom for v in chunks(row,363,476,240) if min(v)<=marker<=max(v)]
            seg=max(segments,key=lambda v:len(v))
            left,right=min(seg),max(seg)
            if right-left<2 or left==363 or right==475:
                raise ValueError("Truncated or missing confidence interval")
            beta=(marker-center)/px_per_log
            se=(right-left)/(2*NormalDist().inv_cdf(.975)*px_per_log)
            estimates[name]={"marker_x":marker,"interval_x":[left,right],"OR":math.exp(beta),
                             "beta":beta,"SE_approx":se,"CI95_approx":[math.exp((x-center)/px_per_log) for x in (left,right)]}
        contributing=[x for n,x in estimates.items() if n!="meta" and not n.endswith("_noage")]
        def pool(rows):
            w=[1/x["SE_approx"]**2 for x in rows]
            beta=sum(a*x["beta"] for a,x in zip(w,rows))/sum(w)
            return {"cohorts":len(rows),"OR":math.exp(beta),"beta":beta,"SE_approx":1/math.sqrt(sum(w))}
        out.update(axis_ticks_px=ticks,axis_labels=labels,pixels_per_natural_log_OR=px_per_log,
                   approximate_row_effects=estimates,all_adjusted_fixed_effect=pool(contributing),
                   SNPTEST_only_adjusted_fixed_effect=pool([estimates[n] for n in selected]),
                   fixed_effect_vs_meta_marker_pixels=abs(math.log(pool(contributing)["OR"]/estimates["meta"]["OR"]))*px_per_log,
                   one_pixel_multiplicative_OR_resolution=math.exp(1/px_per_log))
        blocks[stratum]=out
    return {"locus":info["locus"],"PDF_page":figure-8,"embedded_image_dimensions":[width,height],
            "decoded_pixel_sha256":hashlib.sha256(data).hexdigest(),"strata":blocks}


def main(a):
    path=a.pdf
    if hashlib.sha256(path.read_bytes()).hexdigest()!=PDF_SHA:
        raise ValueError("Unexpected published PDF")
    pdf=PdfReader(path)
    figures={str(n):extract(pdf,n,v) for n,v in PRINTED.items()}
    pooldiff=[block["fixed_effect_vs_meta_marker_pixels"] for fig in figures.values() for block in fig["strata"].values() if "fixed_effect_vs_meta_marker_pixels" in block]
    pairs=[v for fig in figures.values() for block in fig["strata"].values() for v in block["snptest_pairs"].values()]
    crossing=[{"figure":f,"stratum":s,"cohort":c} for f,fig in figures.items() for s,block in fig["strata"].items() for c,v in block["snptest_pairs"].items()
              if (float(v["p_age_adjusted"])<.05)!=(float(v["p_without_age"])<.05)]
    return {"paper":"P107","figures":figures,"paired_age_sensitivity_rows":len(pairs),
            "printed_p_threshold_0_05_crossings":crossing,"max_pooled_vs_printed_marker_pixels":max(pooldiff),
            "interpretation":"Printed rounded MAF/P were visually transcribed. Odds ratios and CI-derived standard errors are approximate digitizations, with the displayed log-axis tick marks as independent calibration. Refitting SNPTEST requires individual genotype probabilities, ascertainment and covariates. No genotype or participant data were derived from figures."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    result=main(a)
    with a.output.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
