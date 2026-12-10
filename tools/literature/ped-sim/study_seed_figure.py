"""Compare historically marker-filtered seeded simulations and the source worksheet with P078 Fig. 3b."""
import argparse
import csv
import hashlib
import json
from math import ceil, floor, hypot
from pathlib import Path
import pymupdf
from study_figure import model_figure, workbook, P078_PDF, PINS, BOOK


def digest(filename):
    return hashlib.sha256(filename.read_bytes()).hexdigest()


def coordinates(row):
    return float(row["sum_IBD>12"]),int(float(row["n_IBD>12"]))


def check(pdf, sheet, summaries, output):
    if digest(pdf)!=PINS[P078_PDF] or digest(sheet)!=PINS[BOOK]:
        raise ValueError("Unexpected paper or Figure 3 source data")
    all_rows=workbook(sheet)
    with pymupdf.open(pdf) as document:
        axes,ink,pixel=model_figure(document[3],(309.598,307.422),(318.190,316.014),(315,62,560,310))
    # The palette uses blue for degree one and black for degree six.
    def like_color(rgb,blue):
        r,g,b=rgb
        return (b-r>=16 and b>=g and g>r and r<195) if blue else max(r,g,b)<105 and max(r,g,b)-min(r,g,b)<52
    def same_color(x,y,radius,blue):
        x0, x1 = axes["x_ticks_points"][0], axes["x_ticks_points"][-1]
        y0, y1 = axes["y_ticks_points"][0], axes["y_ticks_points"][-1]
        sx, sy = (x1-x0)/3500, (y1-y0)/40
        cx, cy = (x0+x*sx)*4-.5, (y0+y*sy)*4-.5
        for i in range(ceil(cx-radius),floor(cx+radius)+1):
            for j in range(ceil(cy-radius),floor(cy+radius)+1):
                if hypot(i-cx,j-cy)>radius:
                    continue
                rgb=pixel(((i+.5)/4-x0)/sx,((j+.5)/4-y0)/sy)
                ink_pixel = (max(rgb)-min(rgb)>=24 and min(rgb)<211) or max(rgb)<140
                if ink_pixel and like_color(rgb,blue):
                    return True
        return False
    cohorts={}
    for name,relationship in [("parent","Parent"),("sib","Full Sib"),("av5","Via Full Sib Deg. 6")]:
        filepath=summaries/f"historical-{name}"/"summary.tsv"
        with filepath.open() as f:
            data=list(csv.DictReader(f,delimiter="\t"))
        filtered={(r["iid1"],r["iid2"]):r for r in data}
        if len(filtered)!=len(data):raise ValueError("Duplicate filtered pair")
        targets=[r for r in all_rows if r["relationship"]==relationship]
        missing=[]
        common=[]
        for row in targets:
            key=row["iid1"],row["iid2"]
            if key not in filtered:
                missing.append({"iid1":key[0],"iid2":key[1],"workbook_xy":coordinates(row)})
            else:
                common.append((coordinates(row),coordinates(filtered[key])))
        scores={}
        for index,kind in enumerate(["worksheet","marker_filtered"]):
            pts=[v[index] for v in common]
            scores[kind]={str(radius):{"any_ink":sum(ink(*xy,radius) for xy in pts),
                "degree_color":sum(same_color(*xy,radius,name!="av5") for xy in pts)} for radius in [2,4,8]}
        cohorts[name]={"historical_summary_sha256":digest(filepath),"all_filtered_output_pairs":len(filtered),
            "published_target_rows":len(targets),"present_target_pairs":len(common),"missing_target_pairs":missing,
            "target_pairs_with_changed_gt12_coordinates":sum(a!=b and (a[1]!=b[1] or abs(a[0]-b[0])>1e-6) for a,b in common),
            "marks_among_present_targets":scores,
            "worksheet_ink_including_all_targets":sum(ink(*coordinates(r),2) for r in targets)}
        if name=="parent":
            cohorts[name]["worksheet_coordinates"],cohorts[name]["historically_filtered_coordinates"]=common[0]
    if [cohorts[c]["present_target_pairs"] for c in ("parent","sib","av5")]!=[1,100,99]:
        raise ValueError("Unanticipated target population")
    report={"status":"PASS","study":"P078","published_panel":"Figure 3b, PDF page 4",
        "renderer":pymupdf.VersionBind,"input_sha256":{"article":digest(pdf),"source_worksheet":digest(sheet)},
        "seeded_simulator":"ped-sim v1.1.16 with the three saved seeds and reconstructed definitions",
        "calibration":axes,"comparison":"Paired on the two exact worksheet identifiers. Each class uses the same denominator for its filtered and worksheet comparisons. The additional missing sixth-degree pair is listed separately.",
        "apertures":"2, 4 and 8 rendered pixels equal 0.5, 1 and 2 PDF points. Any-ink matches use the published study_figure.py rule. Degree-color counts use the blue or black mark color within the aperture; overlapping markers can prevent unique identification.",
        "groups":cohorts}
    with output.open("x",encoding="utf-8") as f:
        json.dump(report,f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("article_pdf","source_xlsx","summaries_dir","output_json"):
        p.add_argument(arg,type=Path)
    a=p.parse_args()
    check(a.article_pdf,a.source_xlsx,a.summaries_dir,a.output_json)
