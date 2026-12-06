#!/usr/bin/env python3
"""Cross-check the P094 publisher's linked-peak dictionary with its separate CAGE reference table."""

import argparse
import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen


def rows(archive, shared, number):
    with archive.open(f"xl/worksheets/sheet{number}.xml") as src:
        for _, row in ET.iterparse(src, events=("end",)):
            if row.tag.endswith("}row"):
                values = {}
                for cell in row.findall("{*}c"):
                    col = re.match("[A-Z]+", cell.get("r")).group()
                    value = cell.findtext("{*}v", "")
                    values[col] = shared[int(value)] if cell.get("t") == "s" else value
                row.clear()
                yield values


def check(path):
    intervals = defaultdict(set)
    links = defaultdict(dict)
    n_ref = 0
    with zipfile.ZipFile(path) as archive:
        shared = [
            "".join(x.itertext())
            for x in ET.fromstring(archive.read("xl/sharedStrings.xml"))
        ]
        refs = rows(archive, shared, 7)
        header = next(refs)
        if [header[x] for x in "ABCDE"] != [
            "chromosome",
            "start",
            "end",
            "start_adj",
            "end_adj",
        ]:
            raise ValueError("Unexpected P094 reference columns")
        for row in refs:
            start, end = int(row["D"]), int(row["E"])
            if start != int(row["B"]) - 100 or end != int(row["C"]) + 100:
                raise ValueError("Unexpected adjusted CAGE interval")
            intervals["chr" + row["A"]].add((start, end))
            n_ref += 1
        records = rows(archive, shared, 2)
        header = next(records)
        if [header[x] for x in "ABCL"] != ["chr", "Link_start", "Link_end", "CAGE"]:
            raise ValueError("Unexpected P094 link columns")
        for row in records:
            chrom, start, end = row["A"], int(row["B"]), int(row["C"])
            if (start, end) in links[chrom]:
                raise ValueError("Duplicated P094 linked region")
            assigned = set()
            for token in [] if row["L"] == "NA" else row["L"].split(","):
                match = re.fullmatch(r"(chr[^-]+)-(\d+)-(\d+)", token)
                if not match or match[1] != chrom:
                    raise ValueError("Invalid P094 CAGE annotation")
                assigned.add((int(match[2]), int(match[3])))
            links[chrom][start, end] = assigned
    counts = Counter()
    for chrom, records in links.items():
        ref = sorted(intervals[chrom])
        active = []
        i = 0
        for (start, end), assigned in sorted(records.items()):
            active = [r for r in active if r[1] >= start]
            while i < len(ref) and ref[i][0] <= end:
                if ref[i][1] >= start:
                    active.append(ref[i])
                i += 1
            expected = {r for r in active if r[0] <= end and r[1] >= start}
            counts["distinct_linked_regions"] += 1
            counts["regions_with_published_CAGE"] += bool(assigned)
            counts["reported_CAGE_intervals"] += len(assigned)
            counts["reported_intervals_in_adj_reference"] += len(
                assigned & intervals[chrom]
            )
            counts["closed_coordinate_overlaps"] += len(expected)
            counts["reported_only"] += len(assigned - expected)
            counts["recomputed_only"] += len(expected - assigned)
            counts["reported_touching_endpoints"] += sum(
                a == end or b == start for a, b in assigned
            )
    if (
        counts["reported_intervals_in_adj_reference"]
        != counts["reported_CAGE_intervals"]
    ):
        raise ValueError("A reported annotation is absent from the original CAGE table")
    return {
        "schema_version": 1,
        "paper": "P094",
        "workbook_source": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/41588_2026_2748_MOESM4_ESM.xlsx",
        "workbook_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "CAGE_rows": n_ref,
        "unique_adjusted_CAGE_intervals": sum(map(len, intervals.values())),
        **dict(counts),
        "scope": "Supplementary Table 2 links are Signac-linked peaks; Supplementary Table 7 contains CAGE intervals. This cross-check does not establish a pycisTopic fit, binarization, or metacell recovery.",
    }


def audit_code():
    commit = "ea1a5fcc81495d889c3d4252f62d658ce53df0b2"
    repo = "AlekErickson/human_face_development"
    api = f"https://api.github.com/repos/{repo}/git/trees/{commit}?recursive=1"
    with urlopen(api, timeout=45) as source:
        tree = json.load(source)
    files = [x for x in tree["tree"] if x["type"] == "blob"]
    if tree.get("truncated") or len(files) != 110:
        raise ValueError("Unexpected original repository tree")
    pattern = re.compile(
        r"pycistopic|binarize_topics|topic_region|cell_topic|cisTopicObject|run_cgs_models|cistopic_obj|SEACells",
        re.I,
    )

    def inspect(entry):
        name = entry["path"]
        with urlopen(
            f"https://raw.githubusercontent.com/{repo}/{commit}/" + quote(name),
            timeout=90,
        ) as source:
            content = source.read()
        object_id = hashlib.sha1(
            b"blob " + str(len(content)).encode() + b"\x00" + content
        ).hexdigest()
        if object_id != entry["sha"]:
            raise ValueError(f"Original Git blob differs for {name}")
        if name.endswith(".ipynb"):
            content = "\n".join(
                "".join(cell.get("source", [])) for cell in json.loads(content)["cells"]
            )
        else:
            content = content.decode("utf-8", errors="replace")
        return name, sorted({term.lower() for term in pattern.findall(content)})

    with ThreadPoolExecutor(max_workers=6) as pool:
        matches = {name: terms for name, terms in pool.map(inspect, files) if terms}
    return {
        "tag": "v1.0.1",
        "commit": commit,
        "files_verified_against_git_blob_ids": len(files),
        "bytes": sum(f["size"] for f in files),
        "matched_filenames_and_terms": matches,
        "search_expression": pattern.pattern,
        "scope": "Notebook input cells and other original repository file text. Case-insensitive literal identifier search.",
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument(
        "--audit-code",
        action="store_true",
        help="Read and verify all 110 blobs in the archived Git tree.",
    )
    args = p.parse_args()
    result = check(args.workbook)
    if args.audit_code:
        result["archived_source_code"] = audit_code()
    args.output.write_text(json.dumps(result, indent=2) + "\n")
