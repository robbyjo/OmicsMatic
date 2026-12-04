"""Check published human breast cancer and mouse colitis GSVA endpoints (PyMuPDF 1.26.5, openpyxl 3.1.5)."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import xml.etree.ElementTree as ET

import openpyxl
import pymupdf

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
ARTICLES = {"P020": ("PMC12823405", "41586_2025_9869"), "P165": ("PMC13447109", "41588_2026_2673")}
DIGESTS = {
    "PMC12823405.1.pdf": "597e39565adcd12917e03ea530a72bd9f35723640bbeb24f40f2fab140fa6c7f",
    "PMC13447109.1.pdf": "55e0d28d1578373108a851dfae71e933ff9c622df7741ac93157e218fe92f1b2",
    "PMC12823405.1.xml": "ec1da78d69853eb2820f337702ebe4536d11260d934add189827c2475d764d92",
    "PMC13447109.1.xml": "2edbb05d34566158c092290c10bb0cdecd477bd5689c6fb68e87b122289db251",
    "41586_2025_9869_MOESM4_ESM.xlsx": "f75f7a9c3d035dba85770c8f9c4c36d37ca82c5e1060df2a09eab6ab89805261",
    "41588_2026_2673_MOESM4_ESM.xlsx": "17d231345e14383942b464c205648a05aa6922e72dc7aaacd981ecaeb8d91860",
    "41586_2025_9869_MOESM1_ESM.pdf": "063f7403c439950668991b347e9f6ff1d84f20c93c5eaf18db9fdf2e765ca8eb",
}
PATHWAYS = ["TGF-BETA-SIGNALING", "FATTY-ACID-METABOLISM", "WNT-BETA-CATENIN-SIGNALING", "P53-PATHWAY",
            "ESTROGEN-RESPONSE-EARLY", "INTERFERON-GAMMA-RESPONSE"]
LABELS = ["TGF-β signaling", "Fatty-acid metabolism", "WNT/β-catenin signaling", "P53 pathway",
          "Oestrogen response early", "IFN-γ response"]


def read_inputs(directory, pmc, stem, sources):
    content = {}
    for name, digest in DIGESTS.items():
        if not name.startswith((pmc, stem)):
            continue
        url = BASE + pmc + ".1/" + name
        if directory:
            data = (directory / name).read_bytes()
        else:
            with urllib.request.urlopen(url, timeout=120) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Published source bytes changed: " + name)
        content[name] = data
        sources[name] = {"url": url, "sha256": digest, "bytes": len(data)}
    return content


def p020(files):
    doc = pymupdf.open(stream=files["PMC12823405.1.pdf"], filetype="pdf")
    patient_fig = doc[5]
    correlations = []
    for left, right, name, rho in [(195, 365, "E2F targets", "-0.69"), (365, 550, "G2M checkpoint", "-0.7")]:
        label = patient_fig.get_text(clip=pymupdf.Rect(left, 577, right, 590)).replace("–", "-").replace("−", "-")
        if "R = " + rho + ", P < 2.2 × 10-16" not in label:
            raise ValueError("Figure 3g annotation differs: " + name)
        correlations.append({"comparison_with_GR_activity": name, "spearman_r": float(rho),
                             "two_sided_p_operator": "<", "two_sided_p_bound": 2.2e-16})
    image = doc[20].get_image_info(hashes=True)
    if len(image) != 1 or image[0]["digest"].hex() != "c8f508e9faf7cc6d9cfa7edf966f397b":
        raise ValueError("Expected Extended Data Figure 4 raster changed")
    wb = openpyxl.load_workbook(io.BytesIO(files["41586_2025_9869_MOESM4_ESM.xlsx"]), read_only=True)
    supplement = pymupdf.open(stream=files["41586_2025_9869_MOESM1_ESM.pdf"], filetype="pdf")
    contents = " ".join(supplement[1].get_text().split())
    if "Giggle analysis data from Fig. 1f" not in contents or "Tukey" not in contents:
        raise ValueError("Supplementary table index differs")
    article = " ".join(ET.fromstring(files["PMC12823405.1.xml"]).itertext())
    if not all(x in article for x in ["EGAS00001004944", "paired Wilcoxon", "Spearman"]):
        raise ValueError("Patient data or method references were not found")
    return {"doi": "10.1038/s41586-025-09869-0", "trial": "NCT03454282", "patient_RNA_EGA": "EGAS00001004944",
            "paired_design": "Matched breast tumor RNA before and after five days of fasting-mimicking diet",
            "article_GSVA_version": None, "figure_3g_pdf_page": 6, "figure_3g": correlations,
            "extended_data_4b": {"pdf_page": 21, "image_pixel_dimensions": [image[0]["width"], image[0]["height"]],
                "pdf_image_digest_md5": image[0]["digest"].hex(), "method": "Visually transcribed printed labels in the version-pinned figure raster, upper-right panel b; no dot digitization.",
                "two_sided_paired_Wilcoxon_p": {"GR_activity": 0.0018, "PR_activity": 0.012},
                "displayed_median_direction": "Higher post-FMD for each signature"},
            "source_data_workbook_sheets": wb.sheetnames,
            "supplementary_tables": "Supplementary Tables 1 and 3–10 cover mixed-model tumor results and Table 2 contains GIGGLE. The workbook covers figures 1, 2 and 4 and Extended Data 1, 3 and 5–7.",
            "comparison_limit": "The public endpoints are printed correlations and paired-test P values. No per-patient GSVA score table or pairing key for those tests was found in these sources. Figure 3f and Extended Data 4a/c use ranked GSEA and NES. No patient-level recalculation was performed."}


def p165(files, destination):
    pdf = pymupdf.open(stream=files["PMC13447109.1.pdf"], filetype="pdf")
    page = pdf[3]
    labels = page.get_text(clip=pymupdf.Rect(130, 488, 218, 604))
    if not all(x in labels for x in LABELS):
        raise ValueError("Figure 2g pathway labels differ")
    plot = page.get_pixmap(matrix=pymupdf.Matrix(2, 2))
    wb = openpyxl.load_workbook(io.BytesIO(files["41588_2026_2673_MOESM4_ESM.xlsx"]), read_only=True, data_only=True)
    values = iter(wb["Supp. Table 2"].values)
    header = list(next(values))
    rows = list(values)
    if header != ["p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", "gene"]:
        raise ValueError("Unexpected supplementary contrast schema")
    table = {(r[5], r[6]): r for r in rows}
    if len(table) != len(rows) or len(rows) != 331:
        raise ValueError("Unexpected duplicate or missing cluster/pathway rows")
    with destination.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    results = []
    for pathway, label, y in zip(PATHWAYS, LABELS, [501, 520, 539, 558, 576, 594]):
        for cluster, x in zip([0, 1, 2, 3, 4, 10], [85, 93, 102, 110, 119, 127]):
            red, green, blue = plot.pixel(x * 2, y * 2)
            observed = "grey" if max(red, green, blue)-min(red, green, blue) <= 4 else ("positive" if red > blue else "negative")
            row = table.get((cluster, "HALLMARK-" + pathway))
            expected = "grey" if row is None else ("positive" if row[1] > 0 else "negative")
            if expected != observed:
                raise ValueError("Figure and table disagree at cluster " + str(cluster) + " / " + pathway)
            results.append({"cluster": cluster, "figure_label": label, "pathway": "HALLMARK-" + pathway,
                            "figure_sign": observed, "table_avg_log2FC": row[1] if row else None,
                            "table_p_val_adj": row[4] if row else None})
    return {"doi": "10.1038/s41588-026-02673-0", "spatial_GEO": "GSE334067",
            "geo_record": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334067",
            "article_GSVA_version": None, "study_method": "The authors used SCT-normalized Visium spot expression, removed genes expressed in at most one spot, used mouse Hallmark sets with at least five genes, then scaled GSVA scores and used FindAllMarkers for each cluster versus the rest without log fold-change or percentage cutoffs.",
            "worksheet": "Supp. Table 2", "table_rows": len(rows), "distinct_paths": len({r[6] for r in rows}),
            "rows_per_cluster": dict(sorted(Counter(r[5] for r in rows).items())),
            "table_adjusted_P_equal_zero_as_stored": sum(r[4] == 0 for r in rows),
            "table_adjusted_P_at_least_0_05": sum(r[4] >= 0.05 for r in rows),
            "export": destination.name, "export_sha256": hashlib.sha256(destination.read_bytes()).hexdigest(),
            "figure_2g_pdf_page": 4, "six_by_six_direction_check": results,
            "figure_sign_counts": dict(Counter(r["figure_sign"] for r in results)),
            "comparison_limit": "Table 2 records published cluster-versus-rest contrast summaries, including entries with adjusted P ≥ 0.05. The six displayed pathway labels were read from the figure. All 36 heatmap cells were checked for red/blue/grey against the sign or absence of a table row. Grey cells retain the article's no-significant-change designation. The exact values come from Table 2; no spot-level expression fitting or individual GSVA scores were reconstructed."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source-dir", type=Path, help="Directory of exact downloaded source files (otherwise use PMC)")
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    sources = {}
    data = {tag: read_inputs(args.source_dir, pmc, stem, sources) for tag, (pmc, stem) in ARTICLES.items()}
    endpoints = {"P020": p020(data["P020"]), "P165": p165(data["P165"], args.out / "P165-SUPP-TABLE2.tsv"), "sources": sources}
    with (args.out / "P020-P165-PUBLISHED-ENDPOINTS.json").open("x", encoding="utf-8") as f:
        json.dump(endpoints, f, indent=2, ensure_ascii=False, allow_nan=False)
        f.write("\n")
