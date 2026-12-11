"""Verify the publicly released optical-mapping study evidence for P082 and P225."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

import pymupdf


SHEET_NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
NS_R = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
OPTICAL_EXTENSIONS = (".smap", ".xmap", ".cmap", ".bnx", ".smap.gz", ".xmap.gz", ".cmap.gz", ".bnx.gz")


def digest(data):
    return hashlib.sha256(data).hexdigest()


def article(raw, paper):
    return " ".join("".join(ET.parse(raw / (paper + ".xml")).getroot().itertext()).split())


def workbook(path):
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        by_name = {s.get("name"): rels[s.get(NS_R)] for s in wb.find("m:sheets", SHEET_NS)}
        strings = ["".join(t.text or "" for t in s.findall(".//m:t", SHEET_NS))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        result = {}
        for name in ["Suppl. Table 1-Assays", "Suppl. Table 3", "Suppl. Table 4"]:
            target = by_name[name]
            entry = target.lstrip("/") if target.startswith("/") else "xl/" + target
            tree = ET.fromstring(z.read(entry))
            records = []
            for row in tree.findall(".//m:sheetData/m:row", SHEET_NS):
                values = {}
                for cell in row.findall("m:c", SHEET_NS):
                    val = cell.findtext("m:v", None, SHEET_NS)
                    if val is not None:
                        col = re.match("[A-Z]+", cell.get("r")).group()
                        values[col] = strings[int(val)] if cell.get("t") == "s" else val
                if values:
                    records.append(values)
            headers = records[1]
            if len(headers) != len(set(headers.values())):
                raise ValueError("Ambiguous header")
            result[name.split("-")[0]] = [dict((h, r.get(col, "")) for col, h in headers.items()) for r in records[2:]]
    return result


def optical_files(names):
    return sorted(n for n in names if n.lower().endswith(OPTICAL_EXTENSIONS))


def figure(raw, name, page, expected_hash):
    with pymupdf.open(raw / name) as doc:
        obj = doc[page - 1]
        caption = " ".join(obj.get_text().split())
        images = obj.get_images()
        if len(images) != 1:
            raise ValueError("Unexpected embedded image count")
        data = doc.extract_image(images[0][0])
        image_hash = digest(data["image"])
        if image_hash != expected_hash:
            raise ValueError("Previously reviewed illustration differs")
        return caption, dict(file=name, page=page, embedded_image_sha256=image_hash,
                             pixels=[data["width"], data["height"]])


def p082(raw):
    text = article(raw, "P082")
    sheets = workbook(raw / "P082-MOESM4.xlsx")
    roster = [r for r in sheets["Suppl. Table 1"] if r["Sample ID"]]
    marked = [r for r in roster if r["Optical genome mapping"] == "x"]
    if sorted(r["Sample ID"] for r in marked) != ["HIAML85", "PDX-CK282", "PDX-CK397"]:
        raise ValueError("Optical subset differs from Methods")
    if "primary HIAML85 sample and xenotransplantation samples from CK282 and CK397" not in text:
        raise ValueError("Corresponding paper assay statement missing")
    segments = sheets["Suppl. Table 3"]
    chr3 = {}
    for sample in ("HIAML85", "CK397"):
        rows = [r for r in segments if r["sample"] == sample and r["chrom"] == "chr3"]
        if not rows:
            raise ValueError("Study chromosome 3 observation set empty")
        intervals = Counter((r["start"], r["end"]) for r in rows if r["sv_call_name"] == "inv")
        chr3[sample] = dict(source_rows=len(rows), cells=len({r["cell"] for r in rows}),
                            event_rows=dict(Counter(r["sv_call_name"] for r in rows)),
                            inversion_intervals=[dict(start=int(k[0]), end=int(k[1]), rows=n)
                                                 for k,n in sorted(intervals.items())])
    footprints = sheets["Suppl. Table 4"]
    if len({(r["segA"], r["segB"]) for r in footprints}) != len(footprints):
        raise ValueError("Repeated source segment pair")
    if "15 high-confidence translocations" not in text or "11 intrachromosomal fusions" not in text:
        raise ValueError("Missing structural-variant results in the full text")
    if len(footprints) != 15:
        raise ValueError("Co-segregation footprint count differs")
    caption, optical_figure = figure(raw, "P082-MOESM1.pdf", 15, "64924bedec5596931e354a7596c5856591cad17c8d3a05c284b31b679f98937e")
    if "consensus map" not in caption or "RPN1/MECOM" not in caption:
        raise ValueError("Optical-mapping figure description differs")
    tree = json.loads((raw / "P082-source-tree.json").read_bytes())
    if tree["truncated"]:
        raise ValueError("Incomplete public code file listing")
    names = [entry["path"] for entry in tree["tree"] if entry["type"] == "blob"]
    return dict(workbook="P082-MOESM4.xlsx", assay_roster=dict(named_specimens=len(roster),
                types=dict(Counter(r["Sample type"] for r in roster)),
                strand_seq_marked=sum(r["Strand-seq"] == "x" for r in roster),
                optical_genome_mapping_marked=len(marked),
                optical_specimens=[{"sample": r["Sample ID"], "type": r["Sample type"]} for r in marked]),
                strand_seq_table3_chr3=chr3, strand_seq_table4_ck282=dict(segment_pairs=len(footprints),
                per_pair_cell_denominators=sorted({int(r["n"]) for r in footprints}),
                positive_correlations=sum(float(r["cor"])>0 for r in footprints),
                negative_correlations=sum(float(r["cor"])<0 for r in footprints),
                reported_correlation_range=[min(float(r["cor"]) for r in footprints),max(float(r["cor"]) for r in footprints)],
                adjusted_p_range=[min(float(r["pBH"]) for r in footprints),max(float(r["pBH"]) for r in footprints)]),
                published_optical_figure=optical_figure, article_reported_ck397_3q_optical_intrachromosomal_fusions=11,
                independent_optical_call_count_available=False,
                public_code_tree=dict(reviewed_files=len(names),native_optical_files=optical_files(names)))


def p225(raw):
    text = article(raw, "P225")
    if "six affected individuals with dup15q" not in text:
        raise ValueError("Missing six affected individuals in study cohort")
    caption, img = figure(raw, "P225-mmc1.pdf", 2, "58d23daf856c47548843d3fef067146e32eefe77f29d7cb0447c916c5af73f16")
    if "Two samples were also validated with optical genome mapping" not in caption or "tetrasomy of the PWACR" not in caption:
        raise ValueError("Figure S1 validation statement differs")
    # IDs below were visually cross-checked against the fingerprinted published illustration.
    a = ["862K", "AN05983", "AN06365", "AN11931", "AN14762", "Z2WU"]
    b = ["AN05983", "AN06365"]
    with pymupdf.open(raw / "P225-mmc1.pdf") as d:
        settings_text = " ".join(d[14].get_text().split())
        sample_table = d[13].get_text()
        if not all(sample in sample_table for sample in b):
            raise ValueError("Optical figure identifiers missing from sequencing QC table")
    settings = ["Bionano Solve version 3.6.1", "Bionano Access 1.6.1", "less than 1%",
                "0 for indels", "0.7 for inversions", "0.3 for intrachromosomal fusions",
                "0.65 for intrachromosomal translocations", "placeholder value of -1"]
    if not all(value in settings_text for value in settings):
        raise ValueError("Published analysis or filter setting differs")
    with zipfile.ZipFile(raw / "P225-mmc2.zip") as data:
        files = sorted(p for p in data.namelist() if not p.startswith("__MACOSX/") and not p.endswith("/"))
    return dict(figure=img, prior_validation_panel_a=a, published_optical_copy_number_panel_b=b,
                dup15q_cohort=len(a), optical_subset=len(b), optical_copy_number_only=True,
                numeric_breakpoints_published_in_figure=False, PWACR_caption_copy_state=4,
                controls_frequency_strict_upper_percent=1, indel_confidence=0,inversion_confidence=0.7,
                intrachromosomal_fusion_confidence=0.3,intrachromosomal_translocation_confidence_as_printed=0.65,
                duplication_confidence_placeholder=-1, score_cutoff_equality_specified=False,
                supplementary_data_archive=dict(scientific_files=len(files), names=files, native_optical_files=optical_files(files)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("raw", type=Path, help="Directory containing the fully restored study references")
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    for r in json.loads(args.inputs.read_bytes()):
        data = (args.raw / r["name"]).read_bytes()
        if (len(data), digest(data)) != (r["bytes"],r["sha256"]):
            raise ValueError("Source reference differs: " + r["name"])
    data = dict(status="PASS", inputs_sha256=digest(args.inputs.read_bytes()), P082=p082(args.raw), P225=p225(args.raw),
                original_solve_and_access="SKIPPED: original study call sets, molecule files and complete matched runtime inputs unavailable")
    with args.out.open("x", encoding="utf-8", newline="\n") as h:
        json.dump(data,h,indent=2)
        h.write("\n")


if __name__=="__main__":
    main()
