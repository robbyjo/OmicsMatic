# SPDX-License-Identifier: GPL-3.0-or-later
"""Reconcile P174 printed Table S2 scores and colors with Table S5 by coordinate."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
from hashlib import sha256
import io
import json
from pathlib import Path
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

import openpyxl
import pdfplumber

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
ARTICLE = BASE + "PMC12824617.1/"
PEJAVER = BASE + "PMC9748256.1/PMC9748256.1.xml"
PINS = {
    "PMC12824617.1.xml": "b695bc3adeb74805fd98a8ff9b5d7d9d14ccbe9d01cc8a6c6c256f76efdc7ec1",
    "PMC9748256.1.xml": "a35e23b760806807b0a42ff80961a42211445d92a59eedd2ba1d600a4416f9b8",
    "mmc1.pdf": "5c57e4b6f86ecd2148f8803c0e097613d1badb50700452825638e33242f51c1e",
    "mmc2.xlsx": "97ef32db7a98d80c9da5ebe045743e20f2ec3eeb73b330fe032d9cc5ec927e5b",
}
HEAD = ["chrom", "pos", "ref", "alt", "transcript", "protein"]


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def load(name):
    url = PEJAVER if name.startswith("PMC974") else ARTICLE + name
    with urllib.request.urlopen(url, timeout=90) as response:
        data = response.read()
    check(sha256(data).hexdigest() == PINS[name], "Check source SHA-256 of " + name)
    return data


def references():
    paper = ET.fromstring(load("PMC12824617.1.xml"))
    check("MutPred2" in "".join(paper.itertext()) and "PMC9748256" in "".join(paper.itertext()), "P174 references")
    calibration = ET.fromstring(load("PMC9748256.1.xml"))
    rows = [["".join(c.itertext()) for c in tr] for tr in calibration.iter("tr")]
    check(["MutPred2", "–", "≤0.010", "(0.010, 0.197]", "(0.197, 0.391]", "[0.737, 0.829)",
           "[0.829, 0.932)", "≥0.932", "–"] in rows, "Pejaver Table 2")
    colors = {(1, 0, 0): "red", (1, 1, 0): "yellow", (0.573, 0.816, 0.314): "green"}
    printed = {}
    with pdfplumber.open(io.BytesIO(load("mmc1.pdf"))) as pdf:
        page = pdf.pages[26]
        words = page.extract_words()
        check(any(w["text"].startswith("MutPred2") and 382 < w["x0"] < 439 for w in words), "S2 header")
        check("NM_012308.3" in page.extract_text(), "S2 selected transcript")
        for r in page.rects:
            fill = r["non_stroking_color"]
            if abs(r["x0"]-382.61) > 0.1 or not 55 < r["width"] < 58 or not isinstance(fill, (tuple, list)):
                continue
            color = colors.get(tuple(round(k, 3) for k in fill))
            if color is None:
                continue
            cells = [w for w in words if r["top"] < (w["top"]+w["bottom"])/2 < r["bottom"]]
            position, = [w["text"][:8] for w in cells if 96 < w["x0"] < 99]
            value, = [w["text"] for w in cells if 383 < w["x0"] < 439]
            check(position not in printed, "Repeated printed position")
            printed[position] = Decimal(value), color
    wb = openpyxl.load_workbook(io.BytesIO(load("mmc2.xlsx")), read_only=True, data_only=True)
    try:
        table = wb["S5_in_silico_scores"].values
        names = next(table)
        entries = [dict(zip(names, row)) for row in table]
    finally:
        wb.close()
    check(len(printed) == len(entries) == 11, "Table S2 and S5 row counts")
    check({str(r["pos"]) for r in entries} == printed.keys(), "S2/S5 position match")
    for r in entries:
        check(str(r["chr"]) == "11" and r["Ensembl_transcriptid"] and r["MutPred_protID"], "S5 identity")
        check(Decimal(str(r["MutPred_score"])) == printed[str(r["pos"])][0], "S2/S5 score differs")
    return printed, entries


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(a, root):
    printed, entries = references()
    queries, scores = [["id", *HEAD]], [["build", *HEAD, "MutPred2_score"]]
    for i, r in enumerate(entries):
        key = [r[k] for k in ("chr","pos","ref","alt","Ensembl_transcriptid","MutPred_protID")]
        queries.append([f"q{i}", *key])
        scores.append(["GRCh38", *key, r["MutPred_score"]])
    scores[1:] = reversed(scores[1:])

    def write(file, rows):
        with file.open("w", newline="", encoding="utf-8") as f:
            csv.writer(f, delimiter="\t").writerows(rows)

    source = root / "scores.tsv"
    write(source, scores)

    def cli(name, rows, lookup=False, code=0):
        path, out = root / (name+".tsv"), root / name
        if rows is not None:
            write(path, rows)
        flags = ["annotate", "--build", "GRCh38", "--scores", source] if lookup else ["evidence"]
        p = subprocess.run([a.java, "-jar", a.jar, "mutpred2-scores", *flags, "--input", path,
                            "--out", out, "--no-config", "--no-log"], cwd=root, capture_output=True, timeout=90)
        check(p.returncode == code, (name, p.returncode, p.stderr[-400:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, name)
            check(not any((out / k).exists() for k in ("evidence.tsv", "annotations.tsv", "summary.tsv")), name)
            return
        return read(out / ("annotations.tsv" if lookup else "evidence.tsv"))

    results = cli("study", queries, True)
    check(len(results) == 11, "Study output size")
    for x, q in zip(results, queries[1:]):
        check(x["id"] == q[0] and x["status"] == "ok" and x["matches"] == "1", "Request status")
        check([x[k] for k in HEAD] == list(map(str, q[1:])), "Lookup context")
        check((Decimal(x["MutPred2_score"]), x["p174_color"]) == printed[x["pos"]], "Printed score or color")
    counts = Counter(x["category"] for x in results)
    check(counts == {"BP4_supporting": 3, "indeterminate": 7, "PP3_moderate": 1}, counts)
    totals = read(root / "study/summary.tsv")
    check(len(totals) == len(counts) and {r["category"]: int(r["rows"]) for r in totals} == counts, "Summary")

    expected = {
        "BP4_strong": ("0", "0.010"), "BP4_moderate": ("0.0100000000000000001", "0.197"),
        "BP4_supporting": ("0.1971", "0.391"), "indeterminate": ("0.3911", "0.73699999999999999999"),
        "PP3_supporting": ("0.737","0.8289"), "PP3_moderate": ("0.829","0.9319"),
        "PP3_strong": ("0.932", "1"), "NA": ("NA",".")}
    edges = [(value, category) for category, values in expected.items() for value in values]
    test = [["id", "MutPred2_score"]] + [[str(i), x[0]] for i, x in enumerate(edges)]
    observed = cli("edges", test)
    check([x["category"] for x in observed] == [x[1] for x in edges], "Thresholds")
    synthetic = [
        ["GRCh38","1",1,"A","C","t1","p1","0.32"],
        ["GRCh38","1",1,"A","C","t2","p2","0.96"],
        ["GRCh38","1",2,"A","C","t1","p1","0.20"],
        ["GRCh38","1",2,"A","C","t1","p1","0.30"],
        ["GRCh38","1",3,"A","C","t1","p1","NA"]]
    write(source, [scores[0], *synthetic])
    statuses = ["ok","ambiguous_context","conflicting_scores","missing_score","not_found",
                "transcript_mismatch","protein_mismatch","reference_mismatch","alternate_mismatch"]
    controls = [[i,"chr1",pos,ref,alt,tx,pr] for i,(pos,ref,alt,tx,pr) in enumerate([
        (1,"A","C","t2","p2"), (1,"A","C",".","."), (2,"A","C","t1","p1"), (3,"A","C","t1","p1"),
        (4,"A","C","t1","p1"), (1,"A","C","t1.1","p1"), (1,"A","C","t1","p2"), (1,"G","C","t1","p1"),
        (1,"A","G","t1","p1")])]
    selected = cli("controls", [queries[0], *controls], True)
    check([r["status"] for r in selected] == statuses and selected[0]["MutPred2_score"] == "0.96", "Context")
    check(all(r["category"] == r["p174_color"] == r["MutPred2_score"] == "NA" for r in selected[1:]),
          "Unresolved data produced a score")
    cli("missing", None, code=3)
    cli("invalid", [test[0], ["x","1.1"]], code=2)
    cli("rank", [["id","MutPred_rankscore"], ["x","0.3"]], code=2)
    return dict(jar_sha256=sha256(a.jar.read_bytes()).hexdigest(), source_sha256=PINS,
                study_rows=len(results), printed_value_matches=len(results), printed_color_matches=len(results),
                unique_transcripts=len({x["transcript"] for x in results}),
                categories=dict(counts), colors=dict(Counter(x["p174_color"] for x in results)),
                rankscore_matches=sum(Decimal(str(x["MutPred_rankscore"])) == printed[str(x["pos"])][0] for x in entries),
                boundary_and_missing_tests=len(edges), lookup_controls=len(controls), inference=False,
                openpyxl=openpyxl.__version__, pdfplumber=pdfplumber.__version__,
                diagnostics={"missing": 3, "out_of_range": 2, "rank_only": 2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--"+key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Specify a new output")
    with tempfile.TemporaryDirectory(dir=args.source, prefix="mutpred-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["study_rows"], result["categories"], result["colors"])
