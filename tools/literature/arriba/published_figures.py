"""Check the original P082/P089 figures, cell-line table and reported AML junction arms."""
import argparse
import hashlib
import json
from pathlib import Path
from urllib.request import urlopen

import fitz
import openpyxl

FILES = {
    "P082-supp.pdf": "cfdbf179f148bc0f3f4d69aba10e20d1c35a38d843ff693ce7bbf940fbef4fc9",
    "P089-main.pdf": "7e6c0cdd4fc60d362dd4cf184af72692290b8869644f34414e8b49113d322325",
    "P089-tables.xlsx": "e04bca4e3380712b3b900dcb1c51df3d85c39b5d48179078b7a0e6d69cd169f5",
    "P082-tables.xlsx": "d20da4a3e88086d5a1832f0a6615f18535d418472f5196402ef33c378182ba1c",
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def require(check, message):
    if not check:
        raise ValueError(message)


def make_report(folder):
    import PIL
    from PIL import Image
    import io

    for name, expected in FILES.items():
        require(sha((folder / name).read_bytes()) == expected, "Publication file changed: " + name)
    with fitz.open(folder / "P082-supp.pdf") as pdf:
        page = pdf[14]
        caption = " ".join(page.get_text().split())
        require("Fusion transcripts between MECOM and the intergenic region of RPN1" in caption,
                "Unexpected P082 supplement")
        element, = page.get_images()
        embedded = pdf.extract_image(element[0])
        with Image.open(io.BytesIO(embedded["image"])) as image:
            require(image.size == (1385, 1385), "P082 figure image changed")
            aml_pixels = sha(image.convert("RGB").tobytes())
    with fitz.open(folder / "P089-main.pdf") as pdf:
        page = pdf[29]
        clip = (60, 190, 545, 307)
        rgb = page.get_pixmap(matrix=fitz.Matrix(3, 3), clip=fitz.Rect(*clip))
        panel_hash = sha(rgb.samples)
        caption = " ".join(pdf[30].get_text().split())
        require("PVT1-ZCCHC7 translocation and CD274-ZCCHC7" in caption and
                "detected by Arriba 2.3.0 and checked in IGV." in caption, "Unexpected lymphoma figure caption")
    wb = openpyxl.load_workbook(folder / "P089-tables.xlsx", read_only=True, data_only=True)
    try:
        rows = list(wb["Sup Table 4"].values)
        headers = list(rows[0])
        fields = ("Cell", "Histology", "ZCCHC7_CNV", "ZCCHC7_SV", "Group", "Transcriptome_Data (GEO & CCLE)")
        cell_rows = {}
        for index, row in enumerate(rows[1:], 2):
            record = dict(zip(headers, row))
            if record["Cell"] in ("SUDHL6", "RCK8"):
                require(record["ZCCHC7_SV"] == "Fusion", "Fusion label differs in the study workbook")
                cell_rows[record["Cell"]] = dict(row=index, **{k: record[k] for k in fields})
        require(cell_rows.keys() == {"SUDHL6", "RCK8"}, "Missing cell line in the study table")
    finally:
        wb.close()
    arms = []
    for bp, figure_arm, gene in [(128618384, "ATCCCAGGCCTGCCGCTCTCTGTGACCTCAG", "LINC01565(42298),RPN1(1585)"),
                                 (169477794, "TTGCTAAAACAAGCTCTCACATTAATTTGG", "MECOM")]:
        start, end = bp - 71, bp + 70
        url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom=chr3;start={start};end={end}"
        with urlopen(url, timeout=45) as response:
            ref = json.load(response)["dna"].upper()
        reverse = ref.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        require(reverse.count(figure_arm) == 1 and len(ref) == end - start, "Published arm differs in GRCh38")
        pos = reverse.index(figure_arm)
        interval = [end - pos - len(figure_arm) + 1, end - pos]
        require(bp in (interval[0], interval[1]), "Published arm does not end at the plotted breakpoint")
        arms.append(dict(partner=gene, chromosome="chr3", breakpoint_1based=bp, plotted_arm=figure_arm,
                         plotted_arm_length=len(figure_arm), oriented_arm_sha256=sha(figure_arm.encode("ascii")),
                         reference_interval_1based_inclusive=interval, strand="-", source=url,
                         uppercase_reference_window_sha256=sha(ref.encode("ascii"))))
    return dict(
        files_sha256=FILES, reader_versions=dict(pymupdf=fitz.VersionBind, pillow=PIL.__version__, openpyxl=openpyxl.__version__),
        P082=dict(source="Supplementary Fig. 3c, PDF page 15 (printed page 14).",
                  study="E-MTAB-14420 / ERP163870", library="CK397 / ERR13632337",
                  panel_rgb_sha256=aml_pixels, source_figure_type="Embedded 1385 × 1385 RGB figure",
                  structural_evidence="Strand-seq and optical genome mapping support the chr3 rearrangement. The CK397 RNA panel shows a junction with the intergenic region near RPN1.",
                  transcript="ENST00000494292.6 (MECOM), displayed from exon 2.", junction_5to3=arms,
                  data_scope="The public bulk RNA data are held in the ArrayExpress-linked ENA study. The paper names EGA for the separate Strand-seq/CITE-seq data."),
        P089=dict(source="Extended Data Fig. 7b on PDF page 30, caption on page 31, and Supplementary Table 4.",
                  panel_render=dict(page_1based=30, pdf_clip_points=clip, scale=3, rgb_sha256=panel_hash),
                  source_table_4=cell_rows,
                  SUDHL6=dict(histology_in_panel="DHL cell line", partner1="PVT1", partner2="ZCCHC7",
                              source_features=["PVT1 intron 1", "ZCCHC7 intron 2", "204 AA", "RING zinc-finger retained"]),
                  RCK8=dict(histology_in_panel="non-DHL cell line", partner1="CD274", partner2="ZCCHC7",
                            source_features=["CD274 3′ UTR", "approximately 32 kb downstream of ZCCHC7", "antisense ZCCHC7"]),
                  primary_tumors="Panel c shows two primary DHL PVT1–ZCCHC7 events and one primary DLBCL downstream-ZCCHC7/IGLL5-exon-3 event. The paper links primary tumor RNA-seq to controlled dbGaP phs000235.v20.p6.",
                  other_modalities="Panel a is a de novo primary DHL DNA-level finding in P11. Panels d/e use St. Jude ProteinPaint data; 17 B-ALL PAX5–ZCCHC7 observations belong to an external cohort.",
                  coordinate_scope="Panel b specifies transcript/regional features. It provides neither nucleotide-resolution coordinates nor the fusion-arm sequences. The genomic build for this RNA reanalysis is unreported. Source GEO RNA processing used GRCh37."))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--originals", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    report = make_report(args.originals)
    with args.out.open("x", encoding="utf-8", newline="\n") as output:
        json.dump(report, output, indent=2, ensure_ascii=False)
        output.write("\n")
