"""Verify P046 metadata in the public workbook against the archived text and figure labels."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

from openpyxl import load_workbook

DOI = "10.1038/s41586-026-10987-6"
BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/"
WORKBOOK_SHA = "7f0bbc8004e81cf1f68ee7ea00663f22e1b51a2282f4224e51d69f7993b500c6"
XML_SHA = "06059f0f86607700494cb0b2477f8a9c03605b8c2089576e3b913baac4036be2"
PDF_SHA = "82ff7df9c9e33b35ba3b067802fa7c64ff53483d20bdd1290bde57b78f11bdc7"
METHOD_SHA = "be45e1d92e47a160bc97cc21a6cdc81a0884080aa2c028d7350532bdcf9e2471"
CAPTION_SHA = "5fcb8c7a74a99c41c29fbe6b80fff98ccff79770b78513196fb2eeac8c562174"

# Outer order is transcribed from the 12 row labels in Extended Data Figure 1f.
PANEL = ["MG_R1", "MG_R2", "MG_R3", "OPC_R1", "OPC_R2", "OPC_R3",
         "vRG_R1", "oRG_R1", "vRG_R2", "oRG_R2", "oRG_R3", "vRG_R3"]
# Panels a and b map the R labels to individuals. Table 1.1 resolves them to library accessions.
INDIVIDUALS = {"vRG": [[7], [8], [11]], "oRG": [[7], [8], [11]],
               "OPC": [[4], [5], [12]], "MG": [[3, 4, 5], [12], [16]]}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def build(xml, pdf, workbook, destination):
    raw = gzip.decompress(xml.read_bytes())
    assert sha(raw) == XML_SHA and sha(pdf.read_bytes()) == PDF_SHA and sha(workbook.read_bytes()) == WORKBOOK_SHA
    doc = ET.fromstring(raw)
    paragraphs = {" ".join("".join(node.itertext()).split()) for node in doc.findall(".//p")}
    hashes = {sha(text.encode()): text for text in paragraphs}
    assert "HPRep" in hashes[METHOD_SHA] and "greater than 0.9" in hashes[METHOD_SHA]
    assert "roughly 10 million" in hashes[METHOD_SHA] and "60 million" in hashes[METHOD_SHA]
    caption = doc.find(".//fig[@id='Fig6']/caption/p")
    assert caption is not None and sha(" ".join("".join(caption.itertext()).split()).encode()) == CAPTION_SHA
    wb = load_workbook(workbook, read_only=True, data_only=True)
    try:
        metadata = list(wb["Tab1_1"].values)
        metrics = list(wb["Tab1_5"].values)
    finally:
        wb.close()
    assert tuple(metadata[3][-4:]) == ("vRG", "oRG", "OPC", "MG")
    headers = metrics[2]
    index = {name: i for i, name in enumerate(headers) if name is not None}
    rows = {r[index["Replicate"]]: r for r in metrics[3:]}
    assert len(rows) == 12 and len(metrics[3:]) == 12
    crosswalk = {}
    measurements = []
    for label in PANEL:
        tissue, rep = label.split("_R")
        expected = ["ARK-2021-" + str(i).zfill(3) for i in INDIVIDUALS[tissue][int(rep)-1]]
        column = metadata[3].index(tissue, len(metadata[3])-4)
        ids = {r[column] for r in metadata if r[0] in expected}
        assert len(ids) == 1
        accession, = ids
        assert {r[0] for r in metadata if r[column] == accession} == set(expected)
        r = rows[accession]
        assert r[index["Individual"]] == (expected[0] if len(expected)==1 else "ARK-2021-003,4,5")
        crosswalk[label] = accession
        measurements.append([label, accession, ",".join(expected), r[index["Age"]], r[index["# Raw reads"]],
                             r[index["# Uniquely mapped and valid reads"]], r[index["# Intra pairs"]],
                             r[index["# Intra pairs >15 kb"]], r[index["Bin size (bp)"]],
                             r[index["Binning range (bp)"]], r[index["Down Sample Ratio"]]])
    assert len(set(crosswalk.values()))==12
    destination.mkdir(parents=True, exist_ok=True)
    output = destination/"P046-LIBRARIES.tsv"
    with output.open("x", encoding="utf8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["figure_label","published_library","individuals","age","raw_reads","unique_valid_reads",
                         "intra_pairs","intra_pairs_gt_15kb","maps_bin_bp","maps_range_bp","table1_downsample_ratio"])
        writer.writerows(measurements)
    provenance = dict(paper_id="P046", doi=DOI, pmcid="PMC13668669", fulltext_xml_sha256=XML_SHA,
                      methods_paragraph_index=37, methods_sha256=METHOD_SHA, caption_sha256=CAPTION_SHA,
                      figure="Extended Data Fig. 1f", printed_page_in_pdf=16,
                      figure_pdf=BASE+"PMC13668669.1.pdf", figure_pdf_sha256=PDF_SHA,
                      workbook_zip=BASE+"41586_2026_10987_MOESM4_ESM.zip", member="2025-05-12504B-s4/Table1.xlsx",
                      workbook_sha256=WORKBOOK_SHA, sheets=["Tab1_1","Tab1_5"],
                      library_table_sha256=sha(output.read_bytes()), displayed_row_labels=PANEL,
                      displayed_pairwise_values=False, n_libraries=12, unique_off_diagonal_pairs=66,
                      source_reported_within_replicate_threshold="Pearson correlation greater than 0.9",
                      hp_sampling="The Methods report roughly 10 million usable reads per sample.",
                      maps_sampling="The Methods describe roughly 60 million usable AND and XOR reads per merged cell type.",
                      reported_hprep_build=None, reported_hprep_resolution=None, reported_hprep_seed=None,
                      reported_hprep_tuning_pair=None)
    with (destination/"P046-FIGURE.json").open("x",encoding="utf8") as out:
        json.dump(provenance,out,indent=2,ensure_ascii=False)
        out.write("\n")


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("xml","pdf","workbook","out"):
        ap.add_argument("--"+name,type=Path,required=True)
    a=ap.parse_args()
    build(a.xml,a.pdf,a.workbook,a.out)
