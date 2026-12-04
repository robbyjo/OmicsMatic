"""Read the original P225 Figure S5A image and independently published expression tables.

Run with Python 3, pypdf, Pillow, and numpy. Both original files are available
from the URLs below; no individual donor or nucleus-level inputs are required.
"""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import zipfile
from xml.etree import ElementTree as ET

import numpy as np
from pypdf import PdfReader

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/"
SOURCES = {"mmc1.pdf": "51b8ce65fb55d295df5fc868c8dcf705761b34672dc7c4e66b26415b2cea7135",
           "mmc2.zip": "444cf8074c411c8dd07c809a153a9e985062593b6f489e814992611c42d80cc0"}
SAMPLES = {"all nuclei": "DEGs_allcells_1.xlsx", "glial nuclei": "DEGs_gliacells_2.xlsx",
           "neuronal nuclei": "DEGs_neuroncells_3.xlsx"}
OUTPUT = Path(__file__).resolve().parents[3] / "docs/literature/infercnv/P225-PUBLISHED-ENDPOINTS.json"


def fingerprint(raw):
    return hashlib.sha256(raw).hexdigest()


def display_statistics(array, palette):
    # Nearest colour to each pixel measured in the same decoded RGB space as
    # the original legend; this quantifies the display rather than the hidden matrix.
    pixels = array.astype(np.int32)
    nearest = ((pixels[:, :, None, :] - palette) ** 2).sum(axis=3).argmin(axis=2)
    delta = pixels[:, :, 0] - pixels[:, :, 2]
    row_red_fraction = (nearest > 4).mean(axis=1)
    return {"width_px": pixels.shape[1], "height_px": pixels.shape[0], "pixels": nearest.size,
            "nearest_legend_swatch_pixel_counts": np.bincount(nearest.ravel(), minlength=9).tolist(),
            "fraction_nearer_any_warm_swatch": float(row_red_fraction.mean()),
            "fraction_nearer_second_or_stronger_warm_swatch": float((nearest >= 6).mean()),
            "row_warm_fraction_q10_median_q90": np.quantile(row_red_fraction, [0.1, 0.5, 0.9]).tolist(),
            "mean_red_minus_blue_8bit": float(delta.mean())}


def figure(path):
    page = PdfReader(path).pages[5]
    caption = " ".join(page.extract_text().split())
    if not all(fragment in caption for fragment in ["Figure S5.", "below grey line", "above grey line"]):
        raise ValueError("Unrecognized P225 Figure S5A caption")
    heat = np.asarray(page.images["/X1"].image.convert("RGB"))
    key = np.asarray(page.images["/X2"].image.convert("RGB"))
    if heat.shape != (560, 759, 3) or key.shape != (260, 90, 3):
        raise ValueError("Original heatmap or colour key dimensions changed")
    if fingerprint(heat.tobytes()) != "0ce9234bd51f52a15b1e1f90b0ccfb6fbbe6d0de6fcc079111b9aef0086911e0":
        raise ValueError("Decoded heatmap RGB changed")
    if fingerprint(key.tobytes()) != "aaa9f7acc62b13bef464153f802f8bf41e0cae35d3cdcd529ccbf881842d4d71":
        raise ValueError("Decoded legend RGB changed")
    # The final two red colour boxes are identical in the source JPEG/PNG;
    # collapse them. Sample the interior of each remaining distinct box.
    positions = [32, 53, 75, 98, 120, 143, 165, 182, 210]
    palette = key[positions, 64, :].astype(np.int32)
    if len({tuple(v) for v in palette.tolist()}) != 9 or not np.array_equal(key[210,64], key[231,64]):
        raise ValueError("Original colour key changed")
    bounds = {"control": [12, 286], "dup15q": [292, 494]}
    separator = heat[288, 38:754].astype(np.int32)
    if not np.all(separator.max(1) == separator.min(1)) or not 95 <= np.median(separator) <= 105:
        raise ValueError("Cannot verify the horizontal grey cohort divider")
    groups = {g: display_statistics(heat[a:b, 38:754], palette) for g,(a,b) in bounds.items()}
    sensitivity = []
    for inset in [0, 1, 2]:
        results = [display_statistics(heat[a+inset:b-inset, 38+inset:754-inset], palette)
                   for a,b in bounds.values()]
        sensitivity.append({"inset_px": inset,
                            "dup15q_minus_control_fraction_warm": results[1]["fraction_nearer_any_warm_swatch"] - results[0]["fraction_nearer_any_warm_swatch"],
                            "dup15q_minus_control_mean_red_minus_blue": results[1]["mean_red_minus_blue_8bit"] - results[0]["mean_red_minus_blue_8bit"]})
    if any(r["dup15q_minus_control_fraction_warm"] <= 0 or r["dup15q_minus_control_mean_red_minus_blue"] <= 0 for r in sensitivity):
        raise ValueError("Differential rendered intensity was not reproduced")
    return {"page_one_based": 6, "panel": "Supplementary Figure S5A", "heatmap_xobject": "/X1",
            "legend_xobject": "/X2", "heatmap_rgb_sha256": fingerprint(heat.tobytes()),
            "legend_rgb_sha256": fingerprint(key.tobytes()), "colour_key_RGB_blue_to_neutral_to_red": palette.tolist(),
            "published_legend_boundary_labels": [0.85,0.89,0.92,0.96,1,1.04,1.07,1.11,1.15],
            "heatmap_x_range_zero_based_half_open_px": [38,754], "cohort_y_ranges_zero_based_half_open_px": bounds,
            "analyzed_scope": "All displayed gene columns within the heatmap interior, excluding dendrogram, annotation strips, header, grey separator, gene labels and external legend. The embedded heatmap image was extracted directly from the original PDF.",
            "measurement_unit": "Raster pixels and displayed image rows. Resampling and figure compression preclude treating these rows as nuclei, inferring cell numbers or decoding original continuous values.",
            "groups": groups, "independent_red_blue_channel_and_crop_robustness": sensitivity}


def tables(path):
    evidence = {}
    with zipfile.ZipFile(path) as supplement:
        inventory = sorted(m for m in supplement.namelist() if not m.startswith("__MACOSX/"))
        if len(inventory) != 11:
            raise ValueError("Published Data S1 archive membership differs")
        for group, name in SAMPLES.items():
            data = supplement.read(name)
            with zipfile.ZipFile(BytesIO(data)) as workbook:
                sheet = ET.fromstring(workbook.read("xl/workbook.xml")).find(".//{*}sheet")
                if sheet.attrib["name"] != "CNV_vs_CON" or sheet.attrib["sheetId"] != "1":
                    raise ValueError("Unexpected first worksheet")
                rows = ET.fromstring(workbook.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
                fields = ["".join(cell.itertext()) for cell in rows[0].findall("{*}c")]
                if fields != ["Gene","p_val","avg_log2FC","pct.1","pct.2","p_val_adj"]:
                    raise ValueError("Unexpected authors' differential-expression table columns")
                selected = {}
                for row in rows[1:]:
                    vals = ["".join(cell.itertext()) for cell in row.findall("{*}c")]
                    if vals[0] in ["UBE3A", "CYFIP1"]:
                        if vals[0] in selected or len(vals) != len(fields):
                            raise ValueError("Duplicate or incomplete marker row")
                        selected[vals[0]] = dict(zip(fields[1:], map(float,vals[1:])))
                if set(selected) != {"UBE3A","CYFIP1"}:
                    raise ValueError("Table is missing a preselected published gene")
                evidence[group] = {"workbook": name, "sha256": fingerprint(data), "sheet": "CNV_vs_CON", "rows": len(rows)-1, "markers": selected}
    return {"role": "Separate differential-expression results from the same study for two specifically discussed duplicated-region genes. Positive average log2 fold changes in the published dup15q versus control contrasts corroborate an expression shift. Stored zero P-values are retained verbatim.",
            "all_published_data_members": inventory, "selected_tables": evidence}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", required=True, type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    files = {}
    for name, digest in SOURCES.items():
        path = args.source_dir / name
        if fingerprint(path.read_bytes()) != digest:
            raise ValueError("Published original differs: " + name)
        files[name] = {"url": PMC + name, "sha256": digest, "bytes": path.stat().st_size}
    result = {"paper_id":"P225", "doi":"10.1016/j.ajhg.2024.07.002", "sources": files,
              "status":"PASS_PUBLISHED_CONTINUOUS_HEATMAP_AND_ORTHOGONAL_EXPRESSION_TABLES",
              "reported_six_state_test":{"study_groups":["dup15q","non-dup15q ASD"], "reported_p":"<0.001",
                    "test":"chi-square", "reported_direction":"more high-gene-dosage states in dup15q",
                    "recomputed":False, "reason":"The public supplemental data do not include state-by-group counts, nucleus-level expression input or caller output. Figure S5A uses a separate dup15q versus control comparison."},
              "same_study_infercnv_runtime":{"status":"SKIPPED_INPUTS_REQUIRE_STUDY_ACCESS",
                    "needed":"Obtain the authorized dbGaP/SFARI count matrices, cell annotations, gene order and original grouping or HMM settings to replay per-nucleus calls. The authors describe the quantification as expression heterogeneity across a germline duplication.",
                    "routes":["https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000639.v3.p1","https://www.sfari.org/resource/sfari-base/"]},
              "figure_readback": figure(args.source_dir / "mmc1.pdf"), "orthogonal_expression_tables": tables(args.source_dir / "mmc2.zip")}
    if args.write:
        OUTPUT.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    elif json.loads(OUTPUT.read_bytes()) != result:
        raise ValueError("Published endpoint evidence differs")
    print("Verified the original P225 Figure S5A and six independent numerical marker rows.")


if __name__ == "__main__":
    main()
