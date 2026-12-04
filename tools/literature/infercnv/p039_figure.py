"""Measure the displayed chromosome 6 clone contrast in the published P039 PDF."""
import argparse
import collections
import hashlib
import io
import json
from pathlib import Path


def digest(data):
    return hashlib.sha256(data).hexdigest()


def longest_colour_band(image, x, y0, y1, target):
    bands = []
    for y in range(y0, y1):
        colour = image.getpixel((x, y))
        if max(abs(a-b) for a, b in zip(colour, target)) < 24:
            if not bands or bands[-1][-1] + 1 != y:
                bands.append([])
            bands[-1].append(y)
    band = max(bands, key=len)
    return band[0], band[-1] + 1


def interior_summary(image, rect, margin):
    x0, y0, x1, y1 = rect
    crop = image.crop((x0+margin, y0+margin, x1-margin, y1-margin))
    freq = collections.Counter(b-r for r, g, b in crop.getdata())
    n = sum(freq.values())
    return {"pixels": n, "mean_blue_minus_red_8bit": sum(x*w for x, w in freq.items()) / n,
            "blue_excess_over_10_fraction": sum(w for x, w in freq.items() if x > 10) / n,
            "red_excess_over_10_fraction": sum(w for x, w in freq.items() if x < -10) / n}


def measure(pdf):
    import fitz
    from PIL import Image
    report = {"pdf": {"file": pdf.name, "bytes": pdf.stat().st_size, "sha256": digest(pdf.read_bytes())},
              "measure": "Raw embedded published image, half-open coordinates from top left, B minus R in 8-bit RGB. Positive values are bluer and indicate lower displayed modified expression. Alternating margins test border sensitivity. Pixels bear no one-to-one correspondence to cells or raw CNV amplitudes.",
              "sets": {}}
    with fitz.open(pdf) as doc:
        for cohort, page, panel, legend, refs in (
            ("SCP2176", 7, "Figure 4d", [0.85, 1.15], {"tumour-1": 249, "tumour-2": 250}),
            ("SCP2171", 26, "Extended Data Figure 8f", [0.90, 1.10], {"tumour-1": 503, "tumour-2": 503}),
        ):
            plots = {}
            for label, xref in refs.items():
                assert xref in {item[0] for item in doc[page-1].get_images()}
                raw = doc.extract_image(xref)["image"]
                image = Image.open(io.BytesIO(raw)).convert("RGB")
                # Count separators from the left chromosome border, checking the printed odd-numbered labels.
                if cohort == "SCP2176":
                    assert image.size == (1289, 587 if label == "tumour-1" else 270)
                    rect = (439, 0, 511, image.height)
                else:
                    assert image.size == (3792, 5042)
                    target = (30, 152, 175) if label == "tumour-1" else (0, 85, 157)
                    y0, y1 = longest_colour_band(image, 625, 3520, 4980, target)
                    rect = (1598, y0, 1737, y1)
                plots[label] = {"image_xref": xref, "extracted_image_sha256": digest(raw),
                                "image_dimensions": list(image.size), "chr6_bounds": list(rect),
                                "margins": {str(v): interior_summary(image, rect, v) for v in (2, 4, 8)}}
            contrasts = {m: plots["tumour-1"]["margins"][m]["mean_blue_minus_red_8bit"] -
                         plots["tumour-2"]["margins"][m]["mean_blue_minus_red_8bit"] for m in ("2", "4", "8")}
            report["sets"][cohort] = {"panel": panel, "pdf_page_one_based": page,
                                      "modified_expression_legend_endpoints": legend, "clones": plots,
                                      "tumour1_minus_tumour2_blue_red_contrast": contrasts,
                                      "tumour1_lower_displayed_chr6_for_all_margins": all(v > 0 for v in contrasts.values())}
    return report


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--pdf", type=Path, required=True)
    arg.add_argument("--out", type=Path, required=True)
    opts = arg.parse_args()
    with opts.out.open("x") as out:
        json.dump(measure(opts.pdf), out, indent=2)
        out.write("\n")
