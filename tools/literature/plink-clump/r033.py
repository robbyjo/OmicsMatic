#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R033 Supplementary Table 4 and the physical grouping of its index SNVs.

The 1,289 supplied rows are post-selection signals. The full ranked input and
the original five ancestral reference panels are absent. This checks locus
construction only. It never ranks an unresolved printed P or models LD.
"""
import argparse
import csv
from collections import Counter
from decimal import Decimal, InvalidOperation
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import sys
from urllib.error import URLError
from urllib.request import urlopen
import xml.etree.ElementTree as ET
from zipfile import ZipFile, BadZipFile


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10937372.1/41586_2024_7019_MOESM3_ESM.xlsx"
SIZE = 985012
SHA256 = "dffba13427f9cec18291211e1667d13150425839451e1a64abe0a240889a26b9"
GAP = 1_000_000
PAD = 500_000
ROWS = range(5, 1294)


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_sheet(local):
    with (local.open("rb") if local else urlopen(URL, timeout=60)) as stream:
        raw = stream.read(SIZE + 1)
    require(len(raw) == SIZE and hashlib.sha256(raw).hexdigest() == SHA256,
            "Mismatched workbook. Restore the pinned Supplementary Tables file.")
    with ZipFile(io.BytesIO(raw)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(sheets[3].get("name") == "ST4", "Incorrect sheet")
        strings = ["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        page = ET.fromstring(book.read("xl/worksheets/sheet4.xml"))
    cells = {}
    for cell in page.iterfind(".//{*}c"):
        x = cell.findtext("{*}v")
        if x is not None:
            cells[cell.get("r")] = strings[int(x)] if cell.get("t") == "s" else x
    merges = {el.get("ref") for el in page.iterfind(".//{*}mergeCell")}
    require(cells["E3"] == "Index SNV" and "b37" in cells["F3"] and "MR-MEGA" in cells["J3"],
            "Unrecognized index, build, or association header")
    return cells, merges


def partition(points):
    groups = []
    for point in sorted(points, key=lambda x: (x["chr"], x["pos"])):
        if (not groups or point["chr"] != groups[-1][-1]["chr"]
                or point["pos"] - groups[-1][-1]["pos"] >= GAP):
            groups.append([])
        groups[-1].append(point)
    return groups


def check(cells, merges):
    points, zeroes = [], []
    reported = {}
    positive = []
    anchors = [i for i in ROWS if f"A{i}" in cells]
    require(len(anchors) == 611 and anchors[0] == ROWS.start, "Unexpected locus count")
    for start, stop in zip(anchors, anchors[1:] + [ROWS.stop]):
        for col in "ABCD":
            require(f"{col}{start}" in cells and all(f"{col}{i}" not in cells for i in range(start+1, stop)),
                    f"Inconsistent locus fields at {col}{start}")
            # ST4 has one locus interval per A/B/D group. C995 is present
            # only on its anchor row and has no vertical merge metadata.
            if stop - start > 1 and col != "C":
                require(f"{col}{start}:{col}{stop-1}" in merges, f"Check merged cell {col}{start}")
        chrom = int(cells[f"B{start}"])
        limits = cells[f"C{start}"].replace(",", "").split("-")
        status = cells[f"D{start}"]
        require(1 <= chrom <= 22 and status in {"Yes", "No"}, f"Invalid locus at row {start}")
        reported[start] = (int(limits[0]), int(limits[1]), status)
        for i in range(start, stop):
            ident, pos = cells[f"E{i}"], int(cells[f"F{i}"])
            p = Decimal(cells[f"J{i}"])
            require(re.fullmatch("rs[0-9]+", ident) and pos > 0, f"Invalid index at row {i}")
            require(p.is_finite() and 0 <= p < Decimal("5e-8"), f"Check P at J{i}")
            if p.is_zero():
                zeroes.append(dict(row=i, id=ident, printed=cells[f"J{i}"]))
            else:
                positive.append(p)
            points.append(dict(chr=chrom, pos=pos, id=ident, row=i, anchor=start))
    require(len(points) == len({r["id"] for r in points}) == 1289, "Duplicate or missing signal")
    require([r["row"] for r in zeroes] == [382, 643, 753, 806, 1097], "Unexpected zero fields")
    groups = partition(points)
    require(len(groups) == len(reported) and len({g[0]["anchor"] for g in groups}) == len(groups),
            "A reported locus was split or merged")
    for group in groups:
        anchor = group[0]["anchor"]
        require(all(p["anchor"] == anchor for p in group), f"Mixed locus at row {anchor}")
        bounds = (max(0, group[0]["pos"] - PAD), group[-1]["pos"] + PAD)
        require(reported[anchor][:2] == bounds, f"Interval differs at row {anchor}")
    ordered = [x for group in groups for x in group]
    gaps = [b["pos"]-a["pos"] for a, b in zip(ordered, ordered[1:]) if a["chr"] == b["chr"]]
    nearby = sum(1 for i, a in enumerate(ordered) for b in ordered[i+1:]
                 if b["chr"] == a["chr"] and b["pos"] - a["pos"] < 5_000_000)
    require(nearby == 5157, "Unexpected number of nearby published index pairs")
    statuses = Counter(rec[2] for rec in reported.values())
    starts_at_zero = [i for i in anchors if reported[i][0] == 0]
    require(statuses == {"Yes": 466, "No": 145} and starts_at_zero == [83, 1069, 1235],
            "Check reported status and chromosome-edge intervals")
    report = dict(
        paper_id="R033", doi="10.1038/s41586-024-07019-6",
        source=URL, bytes=SIZE, sha256=SHA256, sheet="ST4", build="GRCh37",
        signal_rows=len(points), unique_preselected_index_snvs=len({x["id"] for x in points}),
        positive_p_below_5e_8=len(positive), largest_positive_p=str(max(positive)),
        unresolved_printed_p=zeroes, published_loci=len(reported), reconstructed_loci=len(groups),
        matching_intervals=len(groups), previously_reported=dict(statuses),
        interval_note="C995 contains the interval for rows 995 and 996. Only A, B and D merge over both rows.",
        interval_start_zero_rows=starts_at_zero, singleton_loci=sum(len(g) == 1 for g in groups),
        largest_locus_index_count=max(map(len, groups)), index_pairs_strictly_within_5mb=nearby,
        largest_gap_merged=max(x for x in gaps if x < GAP),
        smallest_gap_separating_loci=min(x for x in gaps if x >= GAP),
        gaps_at_1mb=gaps.count(GAP), rule="Group adjacent index positions on a chromosome at gaps <1 Mb. "
        "Pad the two extreme positions by 500 kb after merging. Floor the start at zero as printed.",
        warning="Five printed P values are zero. Keep their rankings unresolved. The candidate association "
        "set, original five reference groups, LD assignments and sentinel rankings were not reconstructed.")
    return report, groups, reported


def load_tsv(path):
    with path.open("r", encoding="utf-8", newline="") as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def compare(args, groups, reported):
    for path in [args.java, args.jar]:
        if not path.is_file():
            raise FileNotFoundError(path)
    folder = args.work.resolve()
    folder.mkdir()
    table = folder / "published-indexes.tsv"
    destination = folder / "geometry"
    with table.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["trait", "chr", "pos", "id"])
        for group in groups:
            for p in group:
                writer.writerow(["T2D", p["chr"], p["pos"], p["id"]])
    flags = ["plink-clump", "leads", "--metric", "preselected", "--locus-pad-bp", str(PAD),
             "--locus-min-bp", "0", "--merge-bp", str(GAP), "--gap", "lt", "--scope", "trait",
             "--genome-build", "GRCh37", "--no-config", "--no-log"]
    response = subprocess.run([args.java.resolve(), "-jar", args.jar.resolve(), *flags,
                               "--input", table, "--out", destination], cwd=folder)
    if response.returncode == 3:
        raise FileNotFoundError("Review the Java output for the skipped input.")
    require(response.returncode == 0, f"Java exited {response.returncode}. Inspect diagnostics in {folder}.")
    loci, members = (load_tsv(destination / name) for name in ["loci.tsv", "membership.tsv"])
    require(len(loci) == len(groups) and len(members) == sum(map(len, groups)), "Wrong Java group or row count")
    require(not load_tsv(destination / "suppressed.tsv"), "Unexpected index suppression")
    observed = {}
    for m in members:
        require(m["trait"] == "T2D" and m["id"] not in observed, "Invalid or repeated Java member")
        observed[m["id"]] = (int(m["chr"]), int(m["pos"]), m["locus"])
    actual = {item["locus"]: item for item in loci}
    matched = set()
    for group in groups:
        ref = group[0]
        code = observed[ref["id"]][2]
        require(code not in matched, f"Repeated Java locus near ST4 row {ref['row']}")
        matched.add(code)
        for p in group:
            require(observed[p["id"]] == (p["chr"], p["pos"], code),
                    f"Java membership differs at ST4 row {p['row']}")
        locus = actual[code]
        require(int(locus["chr"]) == ref["chr"] and int(locus["variants"]) == len(group),
                f"Java variant count or chromosome differs for {code}")
        require((int(locus["start"]), int(locus["end"])) == reported[ref["anchor"]][:2],
                f"Java interval differs for {code}")
        require(locus["lead_id"] == "NA" and locus["lead_pos"] == "NA", f"Unexpected ranking in {code}")
    return dict(jar_sha256=sha(args.jar), flags=flags, supplied_index_records=len(members),
                checked_loci=len(matched), checked_intervals=len(matched), sentinel_ranking=False,
                input_sha256=sha(table), output_sha256={f.name: sha(f) for f in sorted(destination.glob("*.tsv"))})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New report JSON path")
    parser.add_argument("--workbook", type=Path, help="Local copy of the pinned supplement for offline use")
    parser.add_argument("--java", type=Path)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--work", type=Path, help="New directory for optional Java comparison")
    args = parser.parse_args()
    if sum(x is not None for x in [args.java, args.jar, args.work]) not in (0, 3):
        parser.error("For Java verification supply --java, --jar and --work together.")
    if args.out.exists() or not args.out.parent.is_dir():
        parser.error("Provide a new --out path inside an existing directory.")
    try:
        report, groups, reported = check(*read_sheet(args.workbook))
        report["script_sha256"] = sha(Path(__file__))
        if args.work:
            report["java"] = compare(args, groups, reported)
        with args.out.open("x", encoding="utf-8", newline="\n") as handle:
            json.dump(report, handle, indent=2)
            handle.write("\n")
        print("WARNING.", report["warning"], file=sys.stderr)
    except (URLError, FileNotFoundError, TimeoutError) as error:
        parser.exit(3, f"SKIP3. {error}. Restore the workbook or executable and retry with new output paths.\n")
    except (ValueError, OSError, InvalidOperation, BadZipFile, ET.ParseError, KeyError, IndexError) as error:
        parser.exit(2, f"FAIL2. {error}. Check the pinned workbook and any Java output before retrying.\n")


if __name__ == "__main__":
    main()
