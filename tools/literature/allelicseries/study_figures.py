"""Validate transcribed P204 gene labels against color pixels and published cohort counts."""
import argparse
import csv
import json
from collections import Counter
from pathlib import Path
from PIL import Image

# P204 journal PDF, twelfth PDF page, rasterized by pdftoppm at 250 DPI.
# Bounds enclose the gene and P-value labels only, in the published column order.
PANELS = {"Cholesterol":[(21,357,1840,595,627)],"HDL":[(20,360,1840,957,987),(21,357,1841,1136,1168)],
          "LDL":[(22,356,1841,1678,1710)],"Triglycerides":[(24,347,1846,2197,2228)]}
COUNTS = {"Cholesterol":(21,18,20,17,0,6,6,1,8,1,17,4),
          "HDL":(41,27,35,26,5,15,21,4,1,0,24,17),
          "LDL":(22,15,22,15,0,8,7,1,6,1,17,5),
          "Triglycerides":(24,20,21,17,0,9,11,1,3,0,19,5)}
NOVEL = ["BAHCC1","CREB3L3","GYS2","HBB","ROCK2"]


def main(a):
    img=Image.open(a.page12).convert("RGB")
    if img.size!=(2094,2719):raise ValueError("Use 250 dpi journal PDF page 12")
    rows=list(csv.DictReader(a.figure.open(),delimiter="\t"))
    results={}
    for trait,panels in PANELS.items():
        r=[x for x in rows if x["trait"]==trait]
        idx=0
        for n,first,last,top,bottom in panels:
            step=(last-first)/(n-1)
            for i in range(n):
                x=first+i*step
                pixels=img.crop((round(x-step*.46),top,round(x+step*.46),bottom)).getdata()
                red=blue=0
                for R,G,B in pixels:
                    red+=R-G>60 and R-B>60
                    blue+=B-R>60 and G-R>30
                if max(red,blue)<35 or min(red,blue)>.10*max(red,blue):
                    raise ValueError(f"Unknown color {trait}/{r[idx]['gene']}: {red}/{blue}")
                observed="red" if red>blue else "blue"
                if observed!=r[idx]["figure5_label_color"]:
                    raise ValueError(f"Color mismatch: {trait} {r[idx]['gene']} {observed}")
                idx+=1
        assert idx==len(r)==COUNTS[trait][0]
        assert all(0<=float(x["reported_coast_ss_p"])<.05/17503 for x in r)
        assert len({x["gene"] for x in r})==len(r)
        meta,gb,cat,both,neither,absent,ns,nom,bonf,ukonly,share,metaonly=COUNTS[trait]
        assert gb+cat-both+neither==meta and absent+ns+nom+bonf==meta and share+metaonly==meta
        cols=Counter(x["figure5_label_color"] for x in r)
        results[trait]={"figure5_associations":len(r),"figure5_pixel_verified_colors":dict(cols),
             "figure6A":{"Genebass":gb,"GWAS_Catalog":cat,"both":both,"neither":neither},
             "figure6B_TOPMed":{"absent":absent,"nonsignificant":ns,"nominal_only":nom,"Bonferroni":bonf,
                               "nominal_or_better_among_present":(nom+bonf)/(meta-absent)},
             "figureS10":{"UKB_only":ukonly,"shared":share,"meta_only":metaonly}}
    report={"source":"PMC12808971.1, journal PDF page 12 Figure 5, page 13 Figure 6, supplement Figure S10",
            "association_values":len(rows),"unique_genes":len({x["gene"] for x in rows}),"tested_genes":17503,
            "Bonferroni_per_trait":.05/17503,"displayed_zero_p_values":[x["trait"]+"/"+x["gene"] for x in rows if float(x["reported_coast_ss_p"])==0],
            "figure6C_potentially_novel_HDL":NOVEL,"figure5_blue_but_figure6C_novel":[x["gene"] for x in rows if x["trait"]=="HDL" and x["gene"] in NOVEL and x["figure5_label_color"]=="blue"],
            "TOPMed_mean_per_trait_replication_among_present":sum(v["figure6B_TOPMed"]["nominal_or_better_among_present"] for v in results.values())/4,
            "traits":results}
    a.out.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["page12","figure","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
