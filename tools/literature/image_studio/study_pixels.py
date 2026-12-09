"""Reproduce display-raster measurements for two published human-cell Western blot studies."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from collections import defaultdict
from pathlib import Path
from statistics import fmean

from PIL import Image, ImageOps
from openpyxl import load_workbook
from pypdf import PdfReader

from study_references import SOURCES

# Rectangles are fixed manually in the original, published display raster coordinates.
# They are independent measurement regions; the original Image Studio geometry is unavailable.
MODELS = ("P144-3g", "P174-2g", "P174-3b", "P174-2g-pdf", "P174-3b-pdf")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_table(path, names, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        table = csv.writer(stream, delimiter="\t", lineterminator="\n")
        table.writerow(names.split()); table.writerows(rows)


def read_table(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def save(path, value):
    with path.open("x", encoding="utf-8") as stream:
        json.dump(value, stream, indent=2, allow_nan=False); stream.write("\n")


def save_planes(folder, planes, rects):
    channels, regions = [], []
    for label, (image, box) in planes.items():
        plane = ImageOps.invert(image.convert("L")).crop(box)
        file = folder / (label + ".tiff")
        plane.save(file, compression="raw")
        channels.append([label, file.name, 1, "linear"])
        for lane, band, role, x, y, w, h in rects[label]:
            if not (box[0] <= x and x+w <= box[2] and box[1] <= y and y+h <= box[3]):
                raise ValueError("A chosen region falls outside its published display strip")
            regions.append([lane, band, label, role, x-box[0], y-box[1], w, h])
    write_table(folder / "channels.tsv", "channel path page encoding", channels)
    write_table(folder / "regions.tsv", "lane band channel role x y width height", regions)


def prepare(stage):
    for name, (_, digest) in SOURCES.items():
        if sha(stage/name) != digest:
            raise ValueError("Original study file differs: " + name)
    book = load_workbook(stage/"p144-source.xlsx", read_only=True)
    sheets = book.sheetnames; book.close()
    if sheets != ["Figure 3f copy number", "Figure 3i basal OCR", "Figure 3 j k l m ",
                  "Figure 3 p q", "Figure 3r proteomics volc", "Figure 3s proteomics pathw"]:
        raise ValueError("Unrecognized source workbook")
    for case in MODELS:
        folder = stage/case
        folder.mkdir(exist_ok=True)
        if any(folder.iterdir()): raise FileExistsError("Choose fresh preparation directories")
    page = PdfReader(stage/"p144-blots.pdf").pages[0]
    blob = page.images["/Im5"]
    image = blob.image
    if image.size != (640,408) or image.mode != "RGB":
        raise ValueError("Expected original OXPHOS source image")
    bands = [(str(i+1), tag, "band", cx-30, cy-h//2, 60,h)
             for i,cx in enumerate([105,184,263,341,419,495,574])
             for tag,cy,h in [("ATP5A",86,22),("UQCRC2",131,21),("SDHB",249,20),("MT-CO2",308,14),("NDUFB8",327,14)]]
    bands += [("background",str(i),"background",x,y,w,h) for i,(x,y,w,h) in enumerate(
        [(75,175,250,18),(351,173,237,18),(112,359,450,15)],1)]
    save_planes(stage/MODELS[0], {"display":(image,(0,0,640,408))}, {"display":bands})

    image = Image.open(stage/"p174-fig2.jpg")
    if image.size != (747,470):
        raise ValueError("Expected original P174 Figure 2 raster")
    planes, rois = {}, {}
    for tag,top,bottom,cy in [("endogenous",375,397,386),("exogenous",400,421,413),("tubulin",427,449,439)]:
        planes[tag] = (image,(393,top,469,top+22))
        rois[tag] = [(lane,tag,"band",cx-9,cy-3,18,7) for lane,cx in zip(["WT","P235L","Y141C"],[404,431,457])]
        rois[tag] += [("background",str(i),"background",398,y,66,2) for i,y in enumerate([top+2,bottom-4])]
    save_planes(stage/MODELS[1], planes, rois)

    image = Image.open(stage/"p174-fig3.jpg")
    if image.size != (747,277):
        raise ValueError("Expected original P174 Figure 3 raster")
    planes, rois = {}, {}
    for tag,top,bottom,cy in [("KDM2A",186,228,207),("tubulin",232,273,250)]:
        planes[tag] = (image,(88,top,441,top+42))
        rois[tag] = []
        for genotype,centers in [("WT",[104,140,171,203,236]),("P235L",[290,326,356,389,421])]:
            rois[tag] += [(genotype+"-"+str(hour),tag,"band",cx-12,cy-5,24,11)
                          for hour,cx in zip([48,24,12,6,0],centers)]
        rois[tag] += [("background",str(i),"background",x,y,135,3)
                      for i,(x,y) in enumerate([(101,top+6),(288,top+6),(101,bottom-7),(288,bottom-7)])]
    save_planes(stage/MODELS[2], planes, rois)


    prepare_high_resolution(stage)


def prepare_high_resolution(stage):
    article = PdfReader(stage/"p174-article.pdf")
    for case,page,original_size,expected_size,ox,origins in [
        ("P174-2g",8,(747,470),(2017,1270),393,{"endogenous":375,"exogenous":400,"tubulin":427}),
        ("P174-3b",9,(747,277),(2017,747),88,{"KDM2A":186,"tubulin":232})]:
        image = article.pages[page].images[["/Fm0","/Im0"]].image
        if image.size != expected_size or image.mode != "RGB": raise ValueError("Unrecognized article figure")
        sx,sy = image.width/original_size[0], image.height/original_size[1]
        planes, polygons = {}, defaultdict(list)
        for item in read_table(stage/case/"channels.tsv"):
            label = item["channel"]; oy = origins[label]
            with Image.open(stage/case/item["path"]) as source: w,h = source.size
            left,top = round(ox*sx),round(oy*sy)
            planes[label] = image,(left,top,left+round(w*sx),top+round(h*sy))
        for r in read_table(stage/case/"regions.tsv"):
            label=r["channel"]; oy=origins[label]
            x,y,w,h=[int(r[k]) for k in ("x","y","width","height")]
            left,right = round((ox+x)*sx), round((ox+x+w)*sx)
            top,bottom = round((oy+y)*sy), round((oy+y+h)*sy)
            polygons[label].append((r["lane"],r["band"],r["role"],left,top,right-left,bottom-top))
        folder = stage/(case+"-pdf")
        folder.mkdir(exist_ok=True)
        if any(folder.iterdir()):raise FileExistsError("Choose fresh high-resolution preparation directory")
        save_planes(folder,planes,polygons)


def independent(folder):
    channels = {c["channel"]:Image.open(folder/c["path"]).copy() for c in read_table(folder/"channels.tsv")}
    rows, backgrounds = {}, defaultdict(list)
    for reg in read_table(folder/"regions.tsv"):
        x,y,w,h = [int(reg[k]) for k in ("x","y","width","height")]
        plane = channels[reg["channel"]]
        # Scalar reads and Python integer accumulation are independent of Java ImageIO.
        vals = [plane.getpixel((i,j)) for j in range(y,y+h) for i in range(x,x+w)]
        if reg["role"] == "background":
            backgrounds[reg["channel"]].append(fmean(vals))
        else:
            rows[reg["lane"],reg["band"],reg["channel"]] = dict(
                area=len(vals), total=sum(vals), min=min(vals), max=max(vals), mean=fmean(vals))
    for (_,_,channel), values in rows.items():
        values["background"] = fmean(backgrounds[channel])
        values["signal"] = values["total"] - values["area"]*values["background"]
    if "tubulin" in channels:
        control = {lane:values["signal"] for (lane,_,c),values in rows.items() if c=="tubulin"}
        max_control = max(control.values())
        for (lane,_,_),v in rows.items():
            v["normalization_factor"] = control[lane]/max_control
            v["normalized_signal"] = v["signal"]/v["normalization_factor"]
    return rows


def compare(stage, jar):
    report = {"status":"PASS", "package_sha256":sha(jar), "cases":{}}
    ratios = {}
    for case in MODELS:
        folder = stage/case; out = folder/"java-output"
        args = ["java","-jar",str(jar),"image-studio","measure","--channels",str(folder/"channels.tsv"),
                "--regions",str(folder/"regions.tsv"),"--background","user","--out",str(out)]
        if case != MODELS[0]: args += ["--normalization-channel","tubulin"]
        with (folder/"package.log").open("xb") as log:
            subprocess.run(args,stdout=log,stderr=subprocess.STDOUT,check=True)
        oracle = independent(folder)
        fields = list(next(iter(oracle.values())))
        write_table(folder/"scalar-expected.tsv","lane band channel " + " ".join(fields),
                    [list(key)+[v[k] for k in fields] for key,v in oracle.items()])
        actual = {(r["lane"],r["band"],r["channel"]):r for r in read_table(out/"bands.tsv")}
        if set(oracle) != set(actual): raise ValueError("Published-raster row keys differ")
        checked = 0
        for key,v in oracle.items():
            for field,ref in v.items():
                if not math.isclose(float(actual[key][field]), ref, abs_tol=1e-8, rel_tol=1e-12):
                    raise ValueError(f"Java {case} {key} {field} differs from scalar-pixel calculation")
                checked += 1
        report["cases"][case] = dict(bands=len(oracle), numerical_fields_matched=checked,
            negative_background_corrected_signals=sum(v["signal"] < 0 for v in oracle.values()),
            input_plane_sha256={p.name:sha(p) for p in sorted(folder.glob("*.tiff"))},
            region_table_sha256=sha(folder/"regions.tsv"), background_method="unweighted mean of the means of the explicit background rectangles")
        if case == "P144-3g":
            # The authors outlined lane 1 and lanes 6-7 in their source PDF.
            comparisons = {tag: [oracle[lane,tag,"display"]["signal"]/oracle["1",tag,"display"]["signal"]
                                for lane in ("6","7")] for tag in ("ATP5A","UQCRC2","SDHB","MT-CO2","NDUFB8")}
            ratios["Figure_3g"] = comparisons
            targets = comparisons["MT-CO2"] + comparisons["NDUFB8"]
            others = comparisons["ATP5A"] + comparisons["UQCRC2"] + comparisons["SDHB"]
            report["P144_Fig3g_treated_to_WT_displayed_signal"] = {
                "target_comparisons":len(targets), "target_comparisons_below_WT":sum(v<1 for v in targets),
                "MT_CO2_and_NDUFB8_range":[min(targets),max(targets)],
                "other_three_markers_range":[min(others),max(others)],
                "scope":"Uncropped display image; compare the first and last two lanes outlined in the original PDF. Values are ratios of background-corrected displayed signals."}
        if case.startswith("P174-2g"):
            ratios[case] = {tag:{l:oracle[l,tag,tag]["normalized_signal"]/oracle["WT",tag,tag]["normalized_signal"]
                for l in ["WT","P235L","Y141C"]} for tag in ["endogenous","exogenous"]}
        if case.startswith("P174-3b"):
            ratios[case] = {g:{str(h):oracle[g+"-"+str(h),"KDM2A","KDM2A"]["normalized_signal"]/oracle[g+"-0","KDM2A","KDM2A"]["normalized_signal"]
                for h in [0,6,12,24,48]} for g in ["WT","P235L"]}
    save(stage/"private-ratios.json",ratios)
    report["display_intensity"] = "8-bit publication display raster converted to Pillow L and inverted. Three human-cell panels, fixed analyst-selected rectangles, and explicit regional backgrounds. The study files have no acquisition calibration or author ROI coordinates."
    report["P174_display_sensitivity"] = {}
    for source,suffix in [("public_jpeg",""),("article_pdf_flate","-pdf")]:
        fig2=ratios["P174-2g"+suffix]; fig3=ratios["P174-3b"+suffix]
        report["P174_display_sensitivity"][source] = dict(
            figure_2g_both_P235L_target_to_tubulin_ratios_below_WT=all(v["P235L"]<1 for v in fig2.values()),
            figure_3b_negative_postbaseline_variant_measurements=sum(fig3["P235L"][str(h)]<0 for h in [6,12,24,48]),
            figure_3b_postbaseline_times_with_variant_below_WT=sum(fig3["P235L"][str(h)]<fig3["WT"][str(h)] for h in [6,12,24,48]))
    report["P174_interpretation"] = "The paper names Image Studio under Drosophila blotting. Figures 2g and 3b provide independent representative HEK293T image examples from the same paper; published panels 2h/i and 3c summarize three independent lysates. Display-based ratios are measurements of the shown replicate. Some weak bands in the representative P235L chase fall below the chosen display background. These pixels cannot estimate a reliable half-life. The authors reported half-lives of 7.04 h and 4.35 h from their three replicates."
    report["P144_interpretation"] = "Figure 3g provides an uncropped OXPHOS antibody cocktail raster. The six workbook sheets report other Fig. 3 assays and contain no original numerical band table for panels g/h."
    save(stage/"STUDY-PIXELS.json",report)


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=("prepare","compare"));p.add_argument("stage",type=Path);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if a.operation=="prepare":prepare(a.stage.resolve())
    elif a.jar:compare(a.stage.resolve(),a.jar.resolve())
    else:p.error("compare requires --jar")
