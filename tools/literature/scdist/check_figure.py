"""Compare Figure 3d vector coordinates with all 16 Supplementary Table 7 rows."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import statistics
import xml.etree.ElementTree as ET
import zipfile

import pymupdf


ARTICLE = "82ff7df9c9e33b35ba3b067802fa7c64ff53483d20bdd1290bde57b78f11bdc7"
WORKBOOK = "62920ea48214d61c5a4ab3b5da898b14bda2f69b2b68c71507f259cc15f89def"
CLASSES = {"AC", "RG", "OPC", "eN", "iN", "IPC-eN", "IPC-iN", "IPC-Glia"}
COORDINATE_TOLERANCE_PT = 0.05


def tabulated(path):
    with zipfile.ZipFile(path) as z:
        workbook = ET.fromstring(z.read("xl/workbook.xml"))
        sheet, = [e for e in workbook.findall(".//{*}sheet") if e.get("name") == "Tab7_4"]
        rel = sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
        links = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target, = [e.get("Target") for e in links if e.get("Id") == rel]
        strings = ["".join(item.itertext()) for item in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        xml = ET.fromstring(z.read("xl/" + target))
        rows = []
        for r in xml.findall(".//{*}row"):
            fields = []
            for c in r.findall("{*}c"):
                v = c.findtext("{*}v")
                if v is not None:
                    fields.append(strings[int(v)] if c.get("t") == "s" else v)
            rows.append(fields)
    assert rows[2][:6] == ["Cell_Type", "Distance", "Low", "High", "P-Val", "Knock_Down"]
    data = {(r[5], r[0]): tuple(map(float, r[1:4])) for r in rows[3:] if len(r) >= 6}
    assert set(data) == {(s, c) for s in ("sh4", "sh7") for c in CLASSES} and len(rows[3:19]) == 16
    return data


def audit(pdf, workbook):
    for path, expected in ((pdf, ARTICLE), (workbook, WORKBOOK)):
        assert hashlib.sha256(path.read_bytes()).hexdigest() == expected, path
    published = tabulated(workbook)
    with pymupdf.open(pdf) as doc:
        pg = doc[4]
        words = pg.get_text("words")
        drawings = pg.get_drawings()
        extended = doc[19]
        ext_image, = extended.get_images()
        raster = doc.extract_image(ext_image[0])
        raster_sha = hashlib.sha256(raster["image"]).hexdigest()
        assert raster_sha == "ecf53564146529af8cf410f2012d6403166193ba53acaa8086142b0853750441"
        assert (raster["width"], raster["height"]) == (4071, 2630)
        caption = " ".join(extended.get_text().split())
        assert "Top 3 genes are highlighted" in caption and "feature importance" in caption

    labels = {w[4]: (w[1] + w[3]) / 2 for w in words if 47 < w[0] < 73 and 218 < w[1] < 355 and w[4] in CLASSES}
    assert set(labels) == CLASSES
    black = [s["rect"] for s in drawings if s["type"] == "s" and s["color"] == (0., 0., 0.)]
    ticks = sorted(r.x0 for r in black if 80 < r.x0 < 245 and r.width == 0 and 363 < r.y0 < 364 and 365 < r.y1 < 366)
    tick_labels = sorted(((w[0] + w[2]) / 2, float(w[4])) for w in words if 366 < w[1] < 369 and 78 < w[0] < 245 and w[4].isdigit())
    xs = [t[1] for t in tick_labels]
    assert xs == [0, 5, 10, 15] and len(ticks) == 4
    assert max(abs(t - w[0]) for t, w in zip(ticks, tick_labels)) < 0.05
    slope, intercept = statistics.linear_regression(xs, ticks)
    calibration_error = max(abs(x * slope + intercept - t) for x, t in zip(xs, ticks))
    assert calibration_error < 0.01
    panel = [s for s in drawings if 76 < s["rect"].x0 <= s["rect"].x1 < 275 and 215 < s["rect"].y0 <= s["rect"].y1 < 361]
    mark_types = {"circle": ("c", 4), "triangle": ("l", 3)}
    extracted = {}
    for shape, (kind, edges) in mark_types.items():
        marks = [s for s in panel if s["type"] == "f" and len(s["items"]) == edges and s["items"][0][0] == kind]
        assert len(marks) == 8
        for mark in marks:
            rect = mark["rect"]
            cx, cy = (rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2
            cell = min(labels, key=lambda c: abs(labels[c] - cy))
            assert abs(labels[cell] - cy) < 6
            bars = [s["rect"] for s in panel if s["color"] == mark["fill"] and s["type"] == "s"]
            bar, = [r for r in bars if r.height == 0 and r.width > 2 and abs(r.y0 - cy) < 1.2]
            caps = [r for r in bars if r.width == 0 and abs((r.y0 + r.y1)/2 - bar.y0) < 0.05]
            assert len(caps) == 2
            assert max(abs(x-y) for x,y in zip(sorted(r.x0 for r in caps), [bar.x0, bar.x1])) < 0.05
            assert (shape, cell) not in extracted
            extracted[shape, cell] = tuple((p-intercept)/slope for p in (cx, bar.x0, bar.x1))
    # The panel has no shape key. Evaluate both global assignments explicitly.
    assignments = []
    for first, second in (("sh4", "sh7"), ("sh7", "sh4")):
        mapping = {"circle": first, "triangle": second}
        records = []
        for (shape, cell), values in sorted(extracted.items()):
            study = published[mapping[shape], cell]
            errors = [abs(a-b) for a,b in zip(values, study)]
            records.append(dict(cell_type=cell, shape=shape, table_contrast=mapping[shape],
                                figure=list(values), table=list(study), absolute_error=errors))
        worst = max(max(r["absolute_error"]) for r in records)
        assignments.append((worst, mapping, records))
    (worst, mapping, records), (other_worst, _, _) = sorted(assignments, key=lambda a:a[0])
    assert worst*slope <= COORDINATE_TOLERANCE_PT < other_worst*slope
    return dict(status="PASS", doi="10.1038/s41586-026-10987-6", pdf_page=5, printed_page=799,
                figure="3d", worksheet="Tab7_4", pdf_sha256=ARTICLE, workbook_sha256=WORKBOOK,
                fields_in_order=["distance", "lower", "upper"], independent_experiments_in_caption=4,
                published_classes=len(labels), published_contrasts=2, point_estimates=16,
                interval_endpoints=32, verified_caps=32, tick_x_points=ticks, tick_labels=xs,
                points_per_distance_unit=slope, zero_x_points=intercept,
                max_calibration_residual_points=calibration_error, tolerance_points=COORDINATE_TOLERANCE_PT,
                max_absolute_error_distance=worst, max_absolute_error_points=worst*slope,
                alternative_assignment_max_absolute_error_distance=other_worst, matched_marker_assignment=mapping,
                assignment_basis="The panel has no shape key; both within-panel shape assignments were tested against the released values.",
                extended_data_5c=dict(pdf_page=20, image_sha256=raster_sha, width_px=raster["width"],
                                     height_px=raster["height"], review="Visual inspection of the rendered publisher PDF",
                                     visible_panel="Twelve gene-expression UMAPs in a four-by-three grid.",
                                     caption="Describes a scDist gene feature-importance plot with three highlighted genes.",
                                     conclusion="The displayed panel cannot verify the signed ranking or the number of labels per tail.",
                                     publisher="https://www.nature.com/articles/s41586-026-10987-6/figures/10"),
                rows=records, source_pdf="https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/PMC13668669.1.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("workbook", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.pdf, args.workbook), indent=2, allow_nan=False))
