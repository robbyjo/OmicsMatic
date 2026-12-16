"""Audit the original published LD maps and association tables. Raw image cells stay private."""
import argparse
import csv
import gzip
import hashlib
import json
import tarfile
from pathlib import Path

import numpy as np
import pymupdf
from scipy.ndimage import gaussian_filter1d, map_coordinates
from emmax_study_tables import Workbook

FIGURE_HASH = "5ddff1cc302d24f0ffa8a30a25dbd4514710e45160bdd860ea743d12db1a4def"
PDF_HASH = "836e0ab5bd3f04e3f08494883beefca2005e692b5db0d7098925832ccdf39c49"
# Measured at original image resolution, never from a genotype/LD comparison.
# (ordinal, METSIM S5 rsID, left/right physical tick x)
ANCHORS = [(3, "rs1779430", 48, 1157), (20, "rs1779438", 373, 1489),
           (21, "rs1419286", 392, 1509), (23, "rs10494217", 411, 1528),
           (41, "rs912960", 815, 1939), (42, "rs12091291", 829, 1954)]
LATTICE = {"METSIM": (20.516, 2669.516, 21.1500, 21.0367),
           "UKB": (1129.944, 2660.384, 21.5548, 21.4978)}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def leaders(gray, ordinal, x, side):
    origin, pitch, start, stop = ((10.2, 21.14, 2586, 2605) if side == 0 else (1119, 21.55, 2588, 2606))
    y = np.arange(start+2, stop)
    t = (y-start)/(stop-start)
    scores = {}
    for i in range(52):
        dest = origin + pitch*i
        if abs(dest-x) >= 165:
            continue
        loc = (1-t)*x + t*dest
        flank = (map_coordinates(gray, [y, loc-3], order=1) + map_coordinates(gray, [y, loc+3], order=1))/2
        contrast = np.clip(flank - map_coordinates(gray, [y, loc], order=1), -30, 30)
        scores[i+1] = contrast.mean()+np.median(contrast)
    if max(scores, key=scores.get) != ordinal:
        raise ValueError(f"Unconfirmed optical leader for ordinal {ordinal} in panel {side}")
    return float(scores[ordinal])


def measure_anchors(stage, book, gray):
    s5 = {r["A"].split(":")[0]: int(r["C"]) for _, r in book.rows("Table S5") if r.get("C", "").isdigit()
          and 118916565 <= int(r["C"]) <= 118942565}
    with gzip.open(stage/"reference/P192-rsid.vcf.gz", "rt") as handle:
        ref = {r[2]: int(r[1]) for line in handle if not line.startswith("#") and (r := line.split())}
    positions = np.array([s5[q] for _,q,_,_ in ANCHORS])-s5["rs10494217"]
    marks = np.array([[left, right] for _,_,left,right in ANCHORS])
    output=[]
    for k, (ordn, name, x, y) in enumerate(ANCHORS):
        keep = np.arange(len(ANCHORS)) != k
        projected=[]
        for side in range(2):
            slope, intercept = np.polyfit(positions[keep], marks[keep, side], 1)
            projected.append((marks[k, side]-intercept)/slope+s5["rs10494217"])
        midpoint = float(np.mean(projected))
        candidates = [n for n,pos in ref.items() if abs(pos-midpoint) <= 15]
        if candidates != [name]:
            raise ValueError((name, candidates))
        row = dict(ordinal=ordn, marker=name, position=s5[name], physical_tick_x=[x,y],
                   assignment="caption-identified" if ordn == 23 else "optical position plus METSIM S5",
                   mean_held_out_position_error_bp=midpoint-s5[name], study_S5_ID_matched=True,
                   alternative_reference_records_within_15bp_of_held_out_estimate=0)
        if ordn != 23:
            row["leader_contrast_left_right"]=[leaders(gray,ordn,x,0),leaders(gray,ordn,y,1)]
        output.append(row)
    return len(s5), output


def paper192(stage):
    path = stage/"P192-large.jpg"
    if digest(path) != FIGURE_HASH:
        raise ValueError("Publisher JPEG changed")
    pix = pymupdf.Pixmap(str(path))
    assert (pix.width,pix.height,pix.n) == (2223,3201,3)
    rgb=np.frombuffer(pix.samples, np.uint8).reshape(pix.height,pix.width,3)
    gray=rgb.astype(float).mean(2)
    ii,jj=np.triu_indices(52,1)
    dx=np.array([-3,0,3,-3,0,3,-4,4])
    dy=np.array([-4,-5,-4,4,5,4,0,0])
    bank={}
    report={}
    for group,(ox,oy,px,py) in LATTICE.items():
        xs=ox+(ii+jj-1)*px/2
        ys=oy+(jj-ii-1)*py/2
        samples=map_coordinates(gray,[ys[:,None]+dy,xs[:,None]+dx],order=1,cval=np.nan)
        if np.min(np.isfinite(samples).sum(1))<5:
            raise ValueError("Unmeasurable printed diamond")
        med=np.nanmedian(samples,axis=1)
        intensity=1-med/255
        spread=np.nanpercentile(samples,75,axis=1)-np.nanpercentile(samples,25,axis=1)
        focal=(ii==22)|(jj==22)
        bank[group]=intensity
        report[group]=dict(markers=52,pairs=len(ii),focal_pairs=int(focal.sum()),
                           grayscale_inferred_mean_r2=float(intensity.mean()),
                           grayscale_inferred_median_r2=float(np.median(intensity)),
                           grayscale_inferred_mean_focal_r2=float(intensity[focal].mean()),
                           median_sample_IQR_gray_units=float(np.median(spread)),
                           p95_sample_IQR_gray_units=float(np.quantile(spread,.95)),
                           strong_pairs_estimate_at_0_8=int((intensity>=.8).sum()),
                           strong_pairs_threshold_sensitivity_at_0_78_and_0_82=[int((intensity>=t).sum()) for t in (.78,.82)])
    with (stage/"P192-private-figure-cells.tsv").open("w") as out:
        print("ordinal1","ordinal2","METSIM_grayscale_r2","UKB_grayscale_r2",sep="\t",file=out)
        for i,j,a,b in zip(ii,jj,bank["METSIM"],bank["UKB"]):
            print(i+1,j+1,a,b,sep="\t",file=out)
    book=Workbook(stage/"P192-s.xlsx")
    s5n,anchors=measure_anchors(stage,book,gray)
    s2={r["A"]:{"n":int(r["B"]), "minor_allele_frequency":float(r["C"])} for _,r in book.rows("Table S2")
        if r.get("A") in ("England","Finland")}
    return {"source_figure_sha256":FIGURE_HASH,"source_table_sha256":digest(stage/"P192-s.xlsx"),
            "image_width":pix.width,"image_height":pix.height,"panels":report,"verified_focal_ordinal":23,
            "optically_assigned_additional_anchors":len(anchors)-1,"anchors":anchors,
            "METSIM_S5_regional_markers":s5n,"S2_UKB_country_of_origin":s2,
            "published_ordinal_pair_pearson_between_populations":float(np.corrcoef(bank["METSIM"],bank["UKB"])[0,1]),
            "cell_measurement":"Eight off-center samples; median inverted grayscale, JPEG precision; no author LD tables.",
            "optical_assignment_scope":"Each non-focal candidate was an independent S5 marker. Both publication panels trace the tick to the same ordinal. All other anchors calibrate the held-out physical position. The nearest reference identity is unique within 15 bp of its two-panel mean estimate. Variants absent from the reference cannot be excluded."}


def paper193(stage):
    path=stage/"P193.pdf"
    if digest(path)!=PDF_HASH:
        raise ValueError("Published PDF changed")
    with pymupdf.open(path) as doc:
        page=doc[4]; clip=pymupdf.Rect(416,558,461,603)
        paths=[p for p in page.get_drawings() if clip.contains(p["rect"])]
        diamond=[p for p in paths if p.get("fill") and len(p["items"])==4 and p["rect"].width>40]
        glyphs=[p for p in paths if p.get("fill")== (1.,1.,1.) and len(p["items"])==24]
        if len(diamond)!=1 or len(glyphs)!=2:raise ValueError("Unexpected Figure 1E vector paths")
    book=Workbook(stage/"P193-s2.xlsx")
    rows=[r for n,r in book.rows("TableS2") if n>7 and r.get("D")]
    hit=[r for r in rows if r["D"]=="rs4134826" and r["F"]=="Resistin levels" and "rs2335521" in r["C"].split(",")]
    if len(hit)!=1:raise ValueError("Figure row not unique")
    with tarfile.open(stage/"P193-figures.tar.gz") as tar:
        members=[m.name for m in tar if m.isfile()]
    return {"figure_pdf_sha256":PDF_HASH,"supplement_sha256":digest(stage/"P193-s2.xlsx"),
            "figure_archive_sha256":digest(stage/"P193-figures.tar.gz"),"figure_archive_regular_members":len(members),
            "figure_archive_fig1_panels":sorted({p.split("/")[1] for p in members if "/fig1" in p}),
            "published_diamond_numeric_label":"99","diamond_vector_rgb":list(diamond[0]["fill"]),
            "white_digit_paths":len(glyphs),"white_digit_path_segments":[len(p["items"]) for p in glyphs],
            "preset_and_printed_metric":"Unreported. Methods define r-squared for VCFtools screening and Haploview for graphics.",
            "table_rows":len(rows),"traits":len({r["F"] for r in rows}),"unique_gene_grouped_intron_events":len({(r["A"],r["B"]) for r in rows}),
            "figure_source_row":{"gene":hit[0]["A"],"irQTL_SNPs":hit[0]["C"].split(","),"GWAS_SNP":hit[0]["D"],"trait":hit[0]["F"],"PMID":hit[0]["G"]}}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("stage",type=Path);s=ap.parse_args().stage
    (s/"summary").mkdir(exist_ok=True)
    save(s/"summary/P192-FIGURE.json",paper192(s))
    save(s/"summary/P193-TABLE.json",paper193(s))


if __name__=="__main__":main()
