# SPDX-License-Identifier: GPL-3.0-or-later
"""Recompute the P144 Fig. 3r control with a closed-form t tail and exhaustive candidate search."""
import csv
import json
import math
import re
import statistics
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from verify import arguments, execute, main, read, require, sha, table

SOURCES = {
    "proteinGroups.txt": {
        "offset": 804471545,
        "crc32": "0x70ee4e0e",
        "bytes": 12137912,
        "compressed": 3631017,
        "sha256": "2c9b68dcba7a69c493a56b6192b3b15e97adb34a07a67f2899cb638b46d8af18",
        "archive": {
            "url": "https://ftp.ebi.ac.uk/pride/data/archive/2025/09/PXD057390/MQ_txt.zip",
            "bytes": 808146115,
            "tail_bytes": 65536,
            "tail_sha256": "58c8ce8d89544cc94645deeda16b2f10896733c477929885c2efff8a35b33433"
        },
        "member": "proteinGroups.txt"
    },
    "P144.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/41588_2025_2374_MOESM4_ESM.xlsx",
        "sha256": "e7afeb97a60d0f052a597a9837d357d22ec248bfe7993dce72c5a31bec82560e",
        "bytes": 289197
    },
    "P144.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597822.1/PMC12597822.1.xml",
        "bytes": 169031,
        "sha256": "084f83cf713abecdee19731c157de0d166428cd5dd7cd00efc1a41c335288fc0"
    }
}


def cells(path, name):
    """Read the cached values of a named sheet in the pinned workbook."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

    def strings(node):
        return "".join(e.text or "" for e in node.iter(ns + "t"))

    with ZipFile(path) as z:
        shared = ([strings(e) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
                  if "xl/sharedStrings.xml" in z.namelist() else [])
        links = {e.get("Id"): e.get("Target")
                 for e in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        sheets = ET.fromstring(z.read("xl/workbook.xml")).iter(ns + "sheet")
        key, = [links[e.get(rel)] for e in sheets if e.get("name") == name]
        doc = ET.fromstring(z.read("xl/" + key.removeprefix("/xl/")))
        result = {}
        for cell in doc.iter(ns + "c"):
            val = cell.findtext(ns + "v")
            if cell.get("t") == "s":
                val = shared[int(val)]
            if cell.get("t") == "inlineStr":
                val = strings(cell)
            if val:
                result[cell.get("r")] = val
        return result


def validate(refs):
    for name, pin in SOURCES.items():
        path = refs/name
        require(path.stat().st_size == pin["bytes"] and sha(path) == pin["sha256"], f"Restore {name}")


def first_gn(proteins, header):
    first = header.partition(";")[0]
    match = re.fullmatch(r"(?:sp|tr)\|([^|]+)\|(.*)", first)
    if not match or match[1] != proteins.partition(";")[0]:
        return ""
    labels = [token[3:] for token in match[2].split() if token.startswith("GN=")]
    return labels[0] if len(labels) == 1 else ""


def estimates(path):
    raw, selected, eligible = {}, {}, 0
    with path.open(encoding="utf8", newline="") as stream:
        for r in csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE):
            k = r["id"]
            require(k not in raw, "Duplicate group ID")
            raw[k] = (r["Protein IDs"], r["Gene names"], first_gn(r["Protein IDs"], r["Fasta headers"]))
            if int(r["Unique peptides"]) < 1 or any(r[col] for col in
                    ("Reverse", "Potential contaminant", "Only identified by site")):
                continue
            eligible += 1
            x = [float(r["Reporter intensity corrected "+str(i)]) for i in range(1, 11)]
            if min(x) > 0:
                selected[k] = [math.log2(x[i-1]) for i in (3, 5, 7, 2, 4, 6)]
    require((len(raw), eligible, len(selected)) == (9280, 8815, 8558), "Unexpected panel size")
    medians = list(map(statistics.median, zip(*selected.values())))
    panel = {}
    for k, x in selected.items():
        z = [v-m for v, m in zip(x, medians)]
        a, b = statistics.mean(z[:3]), statistics.mean(z[3:])
        se = math.sqrt(sum((j-u)**2 for j, u in zip(z, [a]*3+[b]*3))/6)
        t = abs(a-b)/se
        h = math.hypot(t, 2)
        # Exact two-sided df=4 tail, with 1-t/h written to avoid cancellation.
        score = -math.log10((4/h/(h+t))**2*(1+t/(2*h)))
        panel[k] = (*raw[k], a-b, score)
    return panel


def solve(panel, points, tol):
    # Lock literal, nonempty one-to-one labels. Enumerate every remaining pair.
    names = Counter(g[1] for g in panel.values())
    freq = Counter(p[0] for p in points.values())
    fixed = {g[1]: k for k, g in panel.items() if g[1] and names[g[1]] == freq[g[1]] == 1}
    remaining = set(panel)-set(fixed.values())
    choices = {}
    for row, (name, _, effect) in points.items():
        if name in fixed:
            continue
        options = []
        for k in remaining:
            _, raw, gn, d, _ = panel[k]
            eligible = name in (raw, gn) if name else not (raw or gn)
            if eligible and abs(effect-d) <= tol:
                options.append(k)
        choices[row] = options
    degree = Counter(k for options in choices.values() for k in options)
    for row, (name, _, _) in points.items():
        if name in fixed:
            yield row, "UNIQUE_NAME", 1, fixed[name]
        elif not choices[row]:
            yield row, "UNMATCHED", 0, ""
        elif len(choices[row]) != 1 or degree[choices[row][0]] != 1:
            yield row, "AMBIGUOUS", len(choices[row]), ""
        else:
            k, = choices[row]
            mode = "NUMERIC_ONLY" if not name else "REPEATED_NAME" if panel[k][1] == name else "FIRST_GN"
            yield row, mode, 1, k


def compare(dest, panel, points, tol):
    links, counts = {}, Counter()
    data = read(dest/"figure.tsv")
    for r, (i, kind, n, k) in zip(data, solve(panel, points, tol), strict=True):
        name, score, effect = points[i]
        require((int(r["figure_row"]), r["match"], int(r["candidates"]), r["group_id"]) == (i, kind, n, k),
                f"Assignment at {i}")
        require((r["Name"], float(r["logp1"]), float(r["logFC1"])) == points[i], f"Figure row {i}")
        counts[kind] += 1
        if not k:
            require(all(r[c] == "NA" for c in ("effect", "logp", "effect_error", "logp_error",
                                                "effect_status", "logp_status")), f"Unpaired row {i}")
            continue
        require(k not in links, f"Reused {k}")
        links[k] = (str(i), kind)
        require((r["protein_ids"], r["gene_names"], r["first_gn"]) == panel[k][:3], f"Names at {i}")
        for col, value, published, bound, epsilon in [
                ("effect", panel[k][3], effect, tol, 1e-12), ("logp", panel[k][4], score, .005, 1e-9)]:
            error = abs(value-published)
            require(abs(float(r[col])-value) < epsilon and abs(float(r[col+"_error"])-error) < epsilon
                    and r[col+"_status"] == ("PASS" if error <= bound else "FAIL"), f"{col} at {i}")
            counts[col+"_failures"] += int(error > bound)
    for r, k in zip(read(dest/"panel.tsv"), panel, strict=True):
        require(r["group_id"] == k and (r["figure_row"], r["match"]) == links.get(k, ("", "UNPAIRED"))
                and (r["protein_ids"], r["gene_names"], r["first_gn"]) == panel[k][:3]
                and abs(float(r["effect"])-panel[k][3]) < 1e-12 and abs(float(r["logp"])-panel[k][4]) < 1e-9,
                f"Panel entry {k}")
    counts.update(export_rows=9280, eligible=8815, complete=len(panel), comparisons=len(links),
                  figure_rows=len(points), unpaired_groups=len(panel)-len(links))
    summary = {r["metric"]: int(r["value"]) for r in read(dest/"summary.tsv")}
    require(Counter(summary) == counts, "Summary differs")
    return data, summary


def study():
    args = arguments(__doc__, True)
    jar = sha(args.jar)
    validate(args.refs)
    paragraph = ET.parse(args.refs/"P144.xml").findall("./body//p")[48]
    methods = " ".join("".join(paragraph.itertext()).split())
    require(all(v in methods for v in ("MaxQuant", "1.6.14.0", "Perseus", "1.6.15.0", "at least one group")),
            "Check paper methods")
    book = args.refs/"P144.xlsx"
    cells_by_id = cells(book, "Figure 3r proteomics volc")
    header = ["Name", "logp1", "logFC1"]
    require([cells_by_id[k+"1"] for k in "ABC"] == header, "Check workbook headers")
    points = {i: (cells_by_id.get(f"A{i}", ""), float(cells_by_id[f"B{i}"]), float(cells_by_id[f"C{i}"]))
              for i in range(2, 8560)}
    groups = args.refs/"proteinGroups.txt"
    panel = estimates(groups)
    results, metrics = {}, {}
    for name, tol in [("default", .0000024), ("strict", .000001), ("wide", .00001)]:
        opts = [] if name == "default" else ["--effect-tolerance", str(tol)]
        dest = execute(args, name, groups, book, *opts)
        results[name], metrics[name] = compare(dest, panel, points, tol)
    defaults = results["default"]
    counts = metrics["default"]
    require([counts[col] for col in ("UNIQUE_NAME", "REPEATED_NAME", "FIRST_GN", "NUMERIC_ONLY",
                                      "comparisons", "effect_failures", "logp_failures")]
            == [8223, 319, 15, 1, 8558, 0, 1], "Check candidate counts")
    failures = [r for r in defaults if r["logp_status"] == "FAIL"]
    require([(r["figure_row"], r["Name"], r["group_id"]) for r in failures] == [("6294", "BCAT2", "488")],
            "Unexpected log P discrepancies")
    require([(r["figure_row"], r["group_id"]) for r in defaults if r["match"] == "NUMERIC_ONLY"]
            == [("6768", "4758")], "Check anonymous point")
    require(metrics["strict"]["comparisons"] == 8516 and results["wide"] == defaults, "Tolerance sensitivity")
    # Reverse row order, erase all observed log P values and switch to TSV.
    control = args.work/"control.tsv"
    table(control, header, [(n, 0, d) for n, _, d in reversed(list(points.values()))])
    dest = execute(args, "control", groups, control)
    for r, expected in zip(read(dest/"figure.tsv"), reversed(defaults), strict=True):
        require(float(r["logp1"]) == 0 and all(r[k] == expected[k] for k in ("match", "candidates", "group_id")),
                "Assignment depended on order or log P")
    (args.work/"P144-comparison.tsv").write_bytes((args.work/"default"/"figure.tsv").read_bytes())
    table(args.work/"P144-sensitivity-comparison.tsv", ["setting", *counts],
          [[key, *(row[c] for c in counts)] for key, row in metrics.items()])
    validate(args.refs)
    require(sha(args.jar) == jar, "JAR changed")
    detail = dict(rows=len(points), metrics=metrics, max_effect_error=max(float(r["effect_error"]) for r in defaults),
                  discrepancies=failures, reversed_zeroed_logp_same_links=True)
    report = dict(jar_sha256=jar, study_sha256=sha(Path(__file__)),
                  verifier_sha256=sha(Path(__file__).with_name("verify.py")), P144=detail,
                  tables={p.name: sha(p) for p in args.work.glob("*-comparison.tsv")})
    (args.work/"study.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print("Verified the P144 sensitivity analysis. Review the BCAT2 discrepancy and the unnamed point.")


if __name__ == "__main__":
    main(study)
