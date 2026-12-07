"""Read posterior probability bar heights and false-sign colors from P244 Figure S20."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import fitz


def table(path):
    with path.open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


def tsv(path, rows):
    with path.open("w", newline="") as out:
        w = csv.DictWriter(out, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows({key: ("NA" if value is None or value == "" else value) for key, value in row.items()} for row in rows)


def main(args):
    pdf = fitz.open(args.supplement)
    page = pdf[24]
    if "Figure S20: Bayesian estimates of enrichment" not in page.get_text():
        raise ValueError("Figure S20 caption moved")
    image_id = page.get_images()[0][0]
    image = pdf.extract_image(image_id)["image"]
    pix = fitz.Pixmap(image)
    if (pix.width, pix.height) != (1250, 700):
        raise ValueError("Figure resolution changed")
    # Bar center x coordinates, calibration y at p=0 and p=1, legend tick y at 0.2 and 0.6.
    spec = {
        "platelet": ([(141,217,294),(396,473,550),(650,728,804),(907,983,1059)],
                     ["Early megakaryopoiesis","Late megakaryopoiesis","Protoplatelet formation","Platelet function"],
                     283,84,236,178,(151,265)),
        "panglao": ([(156,260,364),(496,600,702),(838,941,1044)],
                    ["Hematopoietic Stem Cells","Megakaryocytes","Platelets"],633,434,585,525,(501,615)),
    }
    records = []
    null_comparisons = []
    selection = table(args.fits/"selection.tsv")
    for family, (centers, labels, zero, one, tick02, tick06, legend) in spec.items():
        rvalues = {r["id"]:r for r in table(args.fits/(family+"-ashr.tsv"))}
        control = {r["id"]:r for r in table(args.fits/"enrichr-ashr.tsv")}
        ramp = [(y,pix.pixel(1141,y)[:3]) for y in range(legend[0],legend[1]+1)]
        for xs, label in zip(centers,labels):
            for x, factor in zip(xs, (4,11,23)):
                ident = f"F{factor}|{label}"
                val = rvalues[ident]
                # Source bar fill is blue, and the ggplot grid and background are gray.
                colored = [y for y in range(one-4, zero) if pix.pixel(x,y)[2] - pix.pixel(x,y)[0] > 12]
                prob = (zero - min(colored))/(zero-one) if colored else 0.0
                if colored:
                    color = pix.pixel(x,max(colored)-2)
                    distances = [(sum((a-b)**2 for a,b in zip(color,c)),y) for y,c in ramp]
                    min_distance = min(v for v,_ in distances)
                    ys = [y for v,y in distances if v==min_distance]
                    pos = sum(ys)/len(ys)
                    lfsr = 0.2 + 0.4*(tick02-pos)/(tick02-tick06)
                else:
                    lfsr = None
                exact = float(val["PositiveProb"])
                diff = abs(prob-exact)
                lfsr_diff = abs(lfsr-float(val["lfsr"])) if lfsr is not None else None
                if diff > 1.5/(zero-one) or (lfsr_diff is not None and lfsr_diff > .018):
                    raise ValueError((ident, diff, lfsr_diff))
                records.append(dict(panel="S20A" if family=="platelet" else "S20B",id=ident,
                    bar_present=bool(colored),bar_pixels=len(colored),axis_pixels=zero-one,
                    digitized_positive_probability=prob,r_positive_probability=exact,
                    abs_probability_difference=diff,digitized_lfsr=lfsr if lfsr is not None else "",
                    r_lfsr=val["lfsr"],abs_lfsr_difference=lfsr_diff if lfsr_diff is not None else ""))
                if family=="panglao":
                    v = float(control[ident]["PositiveProb"])
                    null_comparisons.append(dict(id=ident, primary=exact, augmented=v, digitized=prob,
                                                 augmented_agrees_within_1_5_pixels=abs(v-prob)<=1.5/(zero-one)))
    args.out.mkdir(exist_ok=True, parents=True)
    tsv(args.out/"STUDY-FIGURE-S20.tsv",records)
    tsv(args.out/"STUDY-LIBRARY-COMPARISON.tsv",null_comparisons)
    tsv(args.out/"STUDY-S11.tsv",table(args.fits/"s11-comparison.tsv"))
    tsv(args.out/"STUDY-FACTOR-SELECTION.tsv",selection)
    effects = []
    for family in ("platelet","panglao","enrichr"):
        counts = {r["id"]:r for r in table(args.fits/(family+"-counts.tsv"))}
        fish = {r["id"]:r for r in table(args.fits/(family+"-fisher.tsv"))}
        for row in table(args.fits/(family+"-ashr.tsv")):
            effects.append(dict(family=family,**(counts[row["id"]]|fish[row["id"]]|row)))
    tsv(args.out/"STUDY-ESTIMATES.tsv", effects)
    s11 = table(args.fits/"s11-comparison.tsv")
    receipt = {"status":"PASS","embedded_image_sha256":hashlib.sha256(image).hexdigest(),
               "workbook_factors":selection,"original_fit_summary":table(args.fits/"versions.tsv")[0],
               "posterior_probability_bars_compared":len(records),
               "false_sign_colors_compared":sum(r["bar_present"] for r in records),
               "max_probability_difference":max(r["abs_probability_difference"] for r in records),
               "max_visible_lfsr_difference":max(r["abs_lfsr_difference"] for r in records if r["bar_present"]),
               "probability_tolerance_pixels":1.5,"color_tolerance":0.018,
               "s11_exact_overlap_sets":sum(r["exact_symbols"]=="TRUE" for r in s11),
               "augmented_bars_agreeing_with_s20b":sum(r["augmented_agrees_within_1_5_pixels"] for r in null_comparisons),
               "limit":"The original numeric Figure S20 plot table was not deposited. Raster comparisons measure finite-resolution agreement. Zero-height bars have no visible color."}
    (args.out/"STUDY-FIGURE.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("supplement","fits","out"):
        p.add_argument("--"+arg,type=Path,required=True)
    main(p.parse_args())
