#!/usr/bin/env python3
"""Audit the P018/P040 deposited projects and the P018 per-cell WFA source tables."""

import argparse
import csv
import hashlib
import io
import json
import math
import re
import statistics
import urllib.request
import shutil
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import h5py

ZEN = "https://zenodo.org/api/records/"
REPO = "https://raw.githubusercontent.com/pulmed/Spatial-proteogenomics-of-tumour-draining-lymph-nodes-/c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d/"
P040 = ["1_prepare_ilastik.cpproj", "2_segment_ilastik.cpproj", "3_measure_mask.cpproj"]
P018 = ["CellProfilerPipelines-main.zip", "MicrogliaMorphologyAnalysis-main.zip"]
SHEETS = {
    11: ["Fig2O_WFA_PV", "ExtendedDataFig6B-WFA"],
    12: ["Fig3T", "ExtendedDataFig9D"],
}


def file_sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def remote(url):
    with urllib.request.urlopen(url, timeout=90) as r:
        return r.read()


def fetch(url, path, md5=None, size=None):
    if not path.exists():
        partial = path.with_name(path.name + ".part")
        with urllib.request.urlopen(url, timeout=180) as src, partial.open("wb") as dst:
            shutil.copyfileobj(src, dst, 1 << 20)
        if size is not None and partial.stat().st_size != size:
            raise ValueError(f"Incomplete source download: {path.name}")
        partial.replace(path)
    if md5 is not None:
        result = hashlib.md5()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1 << 20), b""):
                result.update(block)
        if result.hexdigest() != md5:
            raise ValueError(f"Source checksum differs: {path.name}")


def project_meta(payload):
    with h5py.File(io.BytesIO(payload)) as handle:
        found = []
        for group in handle["Measurements"].values():
            if "Experiment/Pipeline_Pipeline" not in group:
                continue
            experiment = group["Experiment"]
            node = experiment["Pipeline_Pipeline"]
            indices = [x for x in node["index"][:] if x[0] == 0]
            if len(indices) != 1 or indices[0][2] - indices[0][1] != 1:
                raise ValueError("Ambiguous active pipeline record")
            data = bytes(node["data"][indices[0][1]])
            txt = data.decode()
            version = ""
            if "CellProfiler_Version" in experiment:
                vn = experiment["CellProfiler_Version"]
                index = [x for x in vn["index"][:] if x[0] == 0]
                if index:
                    version = vn["data"][index[0][1]].decode()
            found.append(
                {
                    "pipeline_sha256": hashlib.sha256(data).hexdigest(),
                    "cellprofiler_version_in_experiment": version or None,
                    "date_revision": re.search(r"^DateRevision:(\d+)", txt, re.M).group(
                        1
                    ),
                    "modules": re.findall(r"^(\w+):\[module_num:\d+", txt, re.M),
                    "measurement_groups": sorted(group.keys()),
                }
            )
        return {
            "bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
            "active_pipelines": found,
        }


def read_sheets(path, wanted):
    namespace = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    out = {}
    with zipfile.ZipFile(path) as archive:
        strings = [
            "".join(t.itertext())
            for t in ET.fromstring(archive.read("xl/sharedStrings.xml"))
        ]
        relationships = {
            v.get("Id"): v.get("Target")
            for v in ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        }
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        for sheet in workbook.findall(".//m:sheet", namespace):
            name = sheet.get("name")
            if name not in wanted:
                continue
            rel = sheet.get(
                "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
            )
            target = relationships[rel]
            sheet_path = (
                target.lstrip("/") if target.startswith("/") else "xl/" + target
            )
            root = ET.fromstring(archive.read(sheet_path))
            columns = {}
            for row in root.findall(".//m:row", namespace):
                for cell in row.findall("m:c", namespace):
                    field = cell.findtext("m:v", default="", namespaces=namespace)
                    if not field:
                        continue
                    col = re.match("[A-Z]+", cell.get("r")).group()
                    item = columns.setdefault(col, {"text": [], "values": []})
                    if cell.get("t") == "s":
                        item["text"].append(strings[int(field)])
                    else:
                        item["values"].append(float(field))
            out[name] = {}
            for key, item in columns.items():
                vals = item["values"]
                label = item["text"][-1].strip()
                out[name][key] = {
                    "author_group_label": label,
                    "n_cells": len(vals),
                    "min": min(vals),
                    "median": statistics.median(vals),
                    "max": max(vals),
                }
    if set(out) != set(wanted):
        raise ValueError("One or more expected paper source-data sheets were absent")
    return out


def shape_summary(content):
    with io.TextIOWrapper(io.BytesIO(content), encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        fields = ("AreaShape_Area", "AreaShape_Perimeter", "AreaShape_FormFactor")
        if not set(fields).issubset(reader.fieldnames):
            return None
        errors = []
        for row in reader:
            area, perimeter, reported = (float(row[key]) for key in fields)
            if perimeter <= 0 or not all(
                math.isfinite(x) for x in (area, perimeter, reported)
            ):
                raise ValueError("Unreportable released morphology row")
            errors.append(abs(4 * math.pi * area / perimeter**2 - reported))
        return {
            "objects": len(errors),
            "max_abs_error": max(errors),
            "absolute_tolerance": 1e-7,
            "outside_tolerance": sum(x > 1e-7 for x in errors),
        }


def main(source, destination, download=False):
    if download:
        source.mkdir(parents=True, exist_ok=True)
    sources = {}
    for record, names in [
        ("15785196", P018),
        ("20038486", ["masks_spe.rds", "images_spe.rds", "spe_TDLN_Mela.rds"]),
    ]:
        meta = json.loads(remote(ZEN + record))
        listed = {f["key"]: f for f in meta["files"]}
        for name in names:
            path = source / name
            f = listed[name]
            if download:
                fetch(f["links"]["self"], path, f["checksum"].split(":")[-1], f["size"])
            if path.stat().st_size != f["size"]:
                raise ValueError(f"Unexpected size: {name}")
            sources[name] = {
                "source": f["links"]["self"],
                "bytes": f["size"],
                "zenodo_md5": f["checksum"],
                "sha256": file_sha(path),
                "license": meta["metadata"]["license"]["id"],
            }
    p018 = {}
    with zipfile.ZipFile(source / P018[0]) as archive:
        for info in archive.infolist():
            if info.filename.endswith(".cpproj"):
                p018[info.filename] = project_meta(archive.read(info))
    microglia = {}
    with zipfile.ZipFile(source / P018[1]) as archive:
        for info in archive.infolist():
            if info.filename.endswith(".csv"):
                content = archive.read(info)
                with io.TextIOWrapper(
                    io.BytesIO(content), encoding="utf-8-sig", errors="strict"
                ) as f:
                    rows = csv.reader(f)
                    header = next(rows)
                    count = sum(1 for _ in rows)
                microglia[info.filename] = {
                    "data_rows": count,
                    "columns": len(header),
                    "sha256": hashlib.sha256(content).hexdigest(),
                }
                check = shape_summary(content)
                if check is not None:
                    microglia[info.filename]["form_factor_from_area_and_perimeter"] = (
                        check
                    )
    morphology = [
        obj["form_factor_from_area_and_perimeter"]
        for obj in microglia.values()
        if "form_factor_from_area_and_perimeter" in obj
    ]
    if (
        len(morphology) != 10
        or sum(obj["objects"] for obj in morphology) != 10754
        or any(obj["outside_tolerance"] for obj in morphology)
    ):
        raise ValueError(
            "Unexpected P018 morphology object counts or form factor discrepancy"
        )
    p040 = {}
    for name in P040:
        if download:
            fetch(REPO + "scripts/DataProcessing/CellProfiler/" + name, source / name)
        details = project_meta((source / name).read_bytes())
        details["source_url"] = REPO + "scripts/DataProcessing/CellProfiler/" + name
        p040[name] = details
    numerics = {}
    for number, names in SHEETS.items():
        name = f"41586_2025_9770_MOESM{number}_ESM.xlsx"
        path = source / name
        if download:
            fetch(
                "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/" + name, path
            )
        numerics[name] = {
            "source": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12823447.1/" + name,
            "bytes": path.stat().st_size,
            "sha256": file_sha(path),
            "sheets": read_sheets(path, names),
        }
    record = {
        "schema_version": 1,
        "status": "VERIFIED",
        "P018_doi": "10.1038/s41586-025-09770-w",
        "P040_doi": "10.1038/s41586-026-10954-1",
        "source_objects": sources,
        "P018_pipeline_archive": p018,
        "P018_published_microglia_tables": microglia,
        "P018_morphology_check": {
            "tables": len(morphology),
            "objects": sum(x["objects"] for x in morphology),
            "maximum_absolute_error": max(x["max_abs_error"] for x in morphology),
            "outside_absolute_tolerance_1e_minus_7": sum(
                x["outside_tolerance"] for x in morphology
            ),
            "quantity": "Released CellProfiler form factor versus 4 * pi * area / perimeter**2",
        },
        "P018_published_WFA_intensities": numerics,
        "P040_projects": p040,
        "P018_reporting_summary": {
            "cellprofiler_versions": ["4.2.5", "4.2.6"],
            "reporting_summary_sha256": "5d6f1d1fe9bf38d379a3954816183f7e2fa6c4c485aa11ba4feba71f9285c493",
            "scope": "The reporting summary names both versions. The deposited WFA project itself records version 4.2.5. Mouse immunostaining source images and matching manually curated WFA/PV masks were unavailable in the released projects and scientific source tables. Their measurement values are retained as independent published endpoints.",
        },
    }
    destination.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Retrieve only the named original study objects, about 2.6 GB.",
    )
    args = parser.parse_args()
    main(args.source, args.destination, args.download)
