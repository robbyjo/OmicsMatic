#!/usr/bin/env python3
"""Prepare the two P175 Figure 6 regions from public aggregate tables and hg38 RefSeq."""
import argparse
import csv
import hashlib
import io
import json
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

PINS = json.loads(Path(__file__).with_name("p175_sources.json").read_bytes())
LOCI = {"rs34401996": ("chr2", 185890515), "rs2072114": ("chr11", 61837743)}
UCSC = "ncbiRefSeqCurated"
SHEET_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL_NS = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}"
MISSING = {"", "-", ".", "NA"}


def verify(name, raw):
    pin = PINS[name]
    if len(raw) != pin["bytes"] or hashlib.sha256(raw).hexdigest() != pin["sha256"]:
        raise ValueError(f"{name} differs from the pinned study or reference. Restore its recorded GCS generation.")


def fetch_inputs(directory, receipt=None):
    directory.mkdir(exist_ok=True, parents=True)
    for name, pin in PINS.items():
        out = directory / name
        if out.exists():
            verify(name, out.read_bytes())
            continue
        if receipt:
            obj = receipt["public_inputs"][name]
            raw = subprocess.check_output(["gcloud", "storage", "cat", obj["uri"] + "#" + obj["generation"]])
        else:
            with urlopen(pin["source"], timeout=90) as response:
                raw = response.read()
            if "data_time" in pin:
                obj = json.loads(raw)
                keys = ("genome", "track", "chrom", "start", "end", "dataTime", "itemsReturned", UCSC)
                captured = {k: obj[k] for k in keys}
                raw = (json.dumps(captured, sort_keys=True, ensure_ascii=False, separators=(",", ":")) + "\n").encode()
        verify(name, raw)
        with out.open("xb") as f:
            f.write(raw)


def worksheet(workbook, sheet_name):
    with zipfile.ZipFile(workbook) as z:
        shared = ["".join(si.itertext()) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheets = ET.fromstring(z.read("xl/workbook.xml")).find(SHEET_NS + "sheets")
        sheet, = [s for s in sheets if s.get("name") == sheet_name]
        rels = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
        target, = [r.get("Target") for r in rels if r.get("Id") == sheet.get(REL_NS + "id")]
        data = ET.fromstring(z.read("xl/" + target)).find(SHEET_NS + "sheetData")
        def cells(row):
            result = {}
            for cell in row:
                column = re.fullmatch(r"([A-Z]+)[0-9]+", cell.get("r"))[1]
                value = cell.findtext(SHEET_NS + "v", "")
                result[column] = shared[int(value)] if cell.get("t") == "s" else value
            return result
        headers = cells(data[0])
        return [{headers[k]: v for k, v in cells(row).items() if k in headers} for row in data[1:]]


def tsv(path, names, rows):
    with path.open("x", newline="", encoding="utf8") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(rows)


def write_model(source, directory, chrom, left, right):
    model = json.loads(source.read_bytes())
    if (model["genome"], model["track"], model["chrom"], model["start"], model["end"]) != (
            "hg38", UCSC, chrom, left - 1, right):
        raise ValueError("The selected region and the reference annotation do not match")
    exons = []
    for transcript in model[UCSC]:
        starts = list(map(int, transcript["exonStarts"].rstrip(",").split(",")))
        ends = list(map(int, transcript["exonEnds"].rstrip(",").split(",")))
        if len(starts) != len(ends) or len(ends) != int(transcript["exonCount"]):
            raise ValueError("Inconsistent RefSeq exon inventory")
        tx, gene = transcript["name"], transcript["name2"]
        for i, (start, end) in enumerate(zip(starts, ends), 1):
            if end >= left and start + 1 <= right:
                exons.append((chrom, start + 1, end, transcript["strand"], gene, tx, f"{tx}.{i}", gene, "exon"))
    tsv(directory/"genes.tsv", "chrom start end strand gene transcript exon symbol feature", sorted(exons))
    return {"exons": len(exons), "transcripts": len({r[5] for r in exons}), "genes": len({r[4] for r in exons})}


def numeric(entry):
    if entry in MISSING:
        return None
    value = Decimal(entry)
    if not value.is_finite():
        raise ValueError(f"Nonfinite table value: {entry}")
    return value


def write_locus(directory, inputs, lead):
    chrom, pos = LOCI[lead]
    left, right = pos - 400000, pos + 399999
    directory.mkdir()
    count = Counter()
    r2, cadd = set(), set()
    annotations = []
    focal = set()
    records = worksheet(inputs/"table-s7.xlsx", f"{chrom}_{pos}-{lead}")
    for row in records:
        variation = row["#Uploaded_variation"]
        prefix, value = variation.rsplit("_", 1)
        if prefix != chrom:
            raise ValueError(f"Unexpected submitted chromosome: {variation}")
        at, ld = int(value), numeric(row["r2"])
        if ld is None or not 0 <= ld <= 1:
            raise ValueError(f"Invalid LD for {variation}")
        if at < left or at > right:
            count["outside_window"] += 1
            continue
        if ld <= Decimal(".5"):
            count["at_or_below_threshold"] += 1
            continue
        if at == pos:
            focal.add(str(ld))
        count["included_rows"] += 1
        r2.add((at, ld))
        phred = numeric(row.get("CADD_PHRED", ""))
        if phred is not None:
            cadd.add((at, phred))
        else:
            count["missing_cadd_rows"] += 1
        annotations.append((chrom, at, row.get("Location", ""), row.get("Allele", ""),
                            row.get("Feature", ""), row.get("SYMBOL", ""), row.get("Consequence", ""),
                            str(ld), row.get("CADD_PHRED", "")))
    if focal != {"1"}:
        raise ValueError("S7 does not contain expected unit LD for the published focal variant")
    tsv(directory/"annotations.tsv", "chrom submitted_position vep_location allele feature symbol consequence r2 CADD_PHRED", annotations)
    def points(file, values):
        tsv(directory/file, "chrom start end value", [(chrom, a, a, str(v)) for a, v in sorted(values)])
    points("r2.tsv", r2)
    points("cadd.tsv", cadd)
    tracks = [("Coordinates", "axis", ""), ("Table S7 LD", "points", "r2.tsv"),
              ("Table S7 CADD", "points", "cadd.tsv")]
    info = {"rsid": lead, "chromosome": chrom, "from": left, "to": right, "window_bases": right-left+1,
            "S7_sheet_rows": len(records), "S7_rows": dict(count), "S7_distinct_LD_points": len(r2),
            "S7_distinct_CADD_points": len(cadd), "S7_focal_r2": sorted(focal)}
    if chrom == "chr2":
        with (inputs/"table-s8.csv").open(newline="", encoding="utf-8-sig") as f:
            table = list(csv.DictReader(f))
        s8 = []
        for row in table:
            x = Decimal(row["POS"])
            if row["CHROM"] != "2" or not x.is_finite() or x != int(x):
                raise ValueError("Nonintegral or unexpected Table S8 coordinate")
            ld = numeric(row["R2"])
            if ld is not None and not 0 <= ld <= 1:
                raise ValueError("Invalid Table S8 LD")
            if left <= int(x) <= right and ld is not None:
                s8.append((int(x), ld))
        points("s8-r2.tsv", s8)
        tracks.append(("Table S8 R2", "points", "s8-r2.tsv"))
        info.update(S8_source_rows=len(table), S8_numeric_points=len(s8),
                    S8_focal_R2=[str(value) for at,value in s8 if at == pos])
    info["RefSeq"] = write_model(inputs/f"refseq-{chrom}.json", directory, chrom, left, right)
    tracks.append(("RefSeq curated", "gene", "genes.tsv"))
    tsv(directory/"tracks.tsv", "name kind file", tracks)
    (directory/"summary.json").write_text(json.dumps(info, indent=2)+"\n", encoding="utf8")
    return info


def prepare(inputs, output):
    for name in PINS:
        verify(name, (inputs/name).read_bytes())
    if output.exists():
        raise FileExistsError(output)
    with TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp)/"prepared"
        stage.mkdir()
        for lead in LOCI:
            write_locus(stage/lead, inputs, lead)
        stage.rename(output)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="mode", required=True)
    fetch = sub.add_parser("fetch")
    fetch.add_argument("inputs", type=Path)
    fetch.add_argument("--gcs-receipt", type=Path, help="restore the pinned generations instead of the source URLs")
    build = sub.add_parser("prepare")
    build.add_argument("inputs", type=Path)
    build.add_argument("output", type=Path)
    args = ap.parse_args()
    if args.mode == "fetch":
        fetch_inputs(args.inputs, json.loads(args.gcs_receipt.read_bytes()) if args.gcs_receipt else None)
    else:
        prepare(args.inputs, args.output)
