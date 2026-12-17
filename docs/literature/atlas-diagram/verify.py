"""R046 aggregate-data replay and rendered text geometry checks."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

from PIL import Image
import openpyxl

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11578898.1/41586_2024_7571_MOESM3_ESM.xlsx"
PIN = "e28ba7cba2a9396e867ad49526bc4147efaa756395b22bbb5ae2a4bd2d457072"
PAPER = "https://pmc.ncbi.nlm.nih.gov/articles/PMC11578898/"
HEADER = ["role", "label", "tissue", "condition", "cells", "samples", "participants", "mapped"]
# Abstract and Results report approximate atlas sizes at different stages.
# Query yield equals the approximate addition. The denominator is unavailable.
ROWS = [
    ["reference", "Healthy gut", "Gastrointestinal tract", "Healthy controls", "~1100000", 385, 189, "NA"],
    ["query", "Disease cohorts", "Gastrointestinal tract", "Six gastrointestinal diseases", "NA", "NA", "NA", "~500000"],
    ["atlas", "Integrated atlas", "Gastrointestinal tract", "Health and disease", "~1600000", "NA", 271, "NA"]
]


def check(ok, info):
    if not ok:
        raise ValueError(info)


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t").writerows(rows)


def evidence(root):
    with urllib.request.urlopen(URL, timeout=60) as response:
        data = response.read(1_000_000)
    check(hashlib.sha256(data).hexdigest() == PIN, "Supplement changed")
    book = openpyxl.load_workbook(io.BytesIO(data), data_only=True, read_only=True)
    records = list(book.worksheets[0].iter_rows(min_row=3, max_row=31, max_col=7, values_only=True))
    # Table 5 groups by the sample condition, not the donor's disease field.
    samples = [r for r in book.worksheets[4].iter_rows(min_row=3, max_col=7, values_only=True) if any(r)]
    book.close()
    check({r[5] for r in samples} == {"control", "celiac_active", "celiac_treated"}, "Table 5 labels")
    subset = []
    for role, label, condition, rows in [
            ("reference", "Control samples", "Control", [r for r in samples if r[5] == "control"]),
            ("query", "Coeliac samples", "Active or treated", [r for r in samples if r[5] != "control"]),
            ("atlas", "Unpublished subset", "All samples", samples)]:
        n = len({r[3] for r in rows})
        people = len({(r[0], r[2]) for r in rows})
        check(len(rows) == n, "nonunique sample ID")
        subset.append([role, label, ", ".join(sorted({r[6] for r in rows})), condition, "NA", n, people, "NA"])
    check([x[5:7] for x in subset] == [[19, 9], [5, 5], [24, 14]], "Table 5 group sizes")
    write(root / "subset.tsv", [HEADER, *subset])
    check(records[25][0] == "Counts matrix only", records[25])
    studies = [[r[0].strip(), r[1], r[3], r[4], r[6], r[5]] for r in records[:-1] if r[4] is not None]
    sums = [sum(r[i] for r in studies) for i in (3, 4, 5)]
    check(len(studies) == 27 and sums == [records[-1][j] for j in (4, 6, 5)]
          == [1596203, 688, 270], sums)
    write(root / "studies.tsv", [["study", "tissue", "condition", "cells", "samples", "participants"], *studies])
    write(root / "summary.tsv", [HEADER, *ROWS])
    return studies, sums


def run(a, root, name, file, args=(), code=0):
    dest = root / name
    result = subprocess.run([a.java, "-jar", a.jar, "atlas-diagram", "draw", "--input", root / file,
                             "--out", dest, "--no-config", "--no-log", *args],
                            cwd=root, capture_output=True, timeout=60)
    check(result.returncode == code, (result.returncode, result.stderr[-800:]))
    check(json.loads((dest / "analysis-status.json").read_bytes())["exit_code"] == code, name)
    if code:
        marker = "SKIP3" if code == 3 else "FAIL2"
        check(marker.encode() in result.stderr and marker in (dest / "WARNINGS.md").read_text()
              and not list(dest.glob("*.svg")), name)
    return dest


def inspect(file, preview, labels):
    from resvg_py import svg_to_bytes
    svg = file.read_text(encoding="utf8")
    dom = ET.fromstring(svg)
    width, height = map(int, dom.get("viewBox").split()[2:])
    nodes = dom.findall("{*}text")
    check(all(x.tag.split("}")[-1] in {"svg", "title", "desc", "text", "circle", "rect", "path"} for x in dom), file)
    check(len(nodes) > 10, "missing text")
    text = "".join((x.text or "") for x in nodes)
    for value in labels:
        check("".join(value.split()) in "".join(text.split()), value)
    png = svg_to_bytes(svg_string=svg)
    im = Image.open(io.BytesIO(png)).convert("RGB")
    check(im.size == (width, height) and im.getextrema()[0][0] < 120, "blank or mis-sized rendering")
    if preview:
        (preview / (file.stem + ".png")).write_bytes(png)
        (preview / file.name).write_bytes(file.read_bytes())
    # Rasterize independent labels together on a transparent sheet, on separate lines.
    # Move each measured ink box back to the original baseline and test every pair.
    boxes = []
    for start in range(0, len(nodes), 40):
        group = nodes[start:start+40]
        layer = ET.Element("svg", {"xmlns": "http://www.w3.org/2000/svg", "width": "1600",
                                   "height": str(len(group)*90), "font-family": dom.get("font-family")})
        for i, node in enumerate(group):
            item = ET.SubElement(layer, "text", dict(node.attrib))
            item.set("x", "10")
            item.set("y", str(60+i*90))
            item.text = node.text
        alpha = Image.open(io.BytesIO(svg_to_bytes(svg_string=ET.tostring(layer, encoding="unicode")))).getchannel("A")
        for i, node in enumerate(group):
            ink = alpha.crop((0, i*90, 1600, (i+1)*90)).getbbox()
            check(ink and ink[2] < 1600, node.text)
            dx, dy = int(node.get("x"))-10, int(node.get("y"))-60
            x, y, right, bottom = ink[0]+dx, ink[1]+dy, ink[2]+dx, ink[3]+dy
            check(0 <= x < right < width and 0 <= y < bottom < height, node.text)
            for a, b, c, d, other in boxes:
                check(x >= c or y >= d or right <= a or bottom <= b, (node.text, other))
            boxes.append((x, y, right, bottom, node.text))
    return {"width": width, "height": height, "labels": len(nodes), "text_collisions": 0}


def main():
    parser = argparse.ArgumentParser()
    for name in ("java", "jar", "source", "out"):
        parser.add_argument("--"+name, type=lambda s: Path(s).absolute(), required=True)
    parser.add_argument("--preview", type=Path)
    a = parser.parse_args()
    check(not a.out.exists(), "choose a new JSON file")
    if a.preview:
        a.preview.mkdir()
    if (a.source / "deps").is_dir():
        sys.path.append(str(a.source / "deps"))
    with a.jar.open("rb") as stream:
        result = {"jar_sha256": hashlib.file_digest(stream, "sha256").hexdigest(),
                  "table_url": URL, "table_sha256": PIN, "paper": PAPER,
                  "overview_source": "abstract and results, manually transcribed approximations and counts"}
    with tempfile.TemporaryDirectory(dir=a.source) as scratch:
        root = Path(scratch)
        studies, totals = evidence(root)
        general = ["--studies", root / "studies.tsv", "--source", "Oliver et al. (2024)    /    Nature    /    10.1038/s41586-024-07571-1"]
        dest = run(a, root, "paper", "summary.tsv", [*general, "--study-totals", ",".join(map(str, totals)),
                   "--title", "Human gut cell atlas", "--method", "scArches projection with scANVI",
                   "--note", "Initial reference counts are shown. The text reports 271 donors. Supplementary Table 1 sums to 270."])
        result["overview"] = inspect(dest / "atlas.svg", a.preview,
                                     ["≈1,100,000 cells", "385 samples", "189 participants", "≈500,000 mapped cells",
                                      "271 participants", "≈1,600,000 cells", "scArches", "scANVI", "Six gastrointestinal diseases"])
        result["ledger"] = inspect(dest / "studies.svg", a.preview,
                                   [str(v) if isinstance(v, str) else f"{v:,}" for row in studies for v in row])
        with (dest / "study-sums.tsv").open(encoding="utf8") as f:
            row, = csv.DictReader(f, delimiter="\t")
        check(list(map(int, row.values())) == [27, *totals], row)
        bars = [int(r.get("width")) for r in ET.parse(dest / "studies.svg").getroot().findall("{*}rect")
                if r.get("height") == "5"]
        check(bars == [int(182 * x[3] / max(y[3] for y in studies) + 0.5) for x in studies], bars)
        result["study_bar_widths_checked"] = len(bars)
        result["study_sums"] = row
        subset = run(a, root, "table5", "subset.tsv", ["--source", "Supplementary Table 5",
                     "--method", "Metadata only", "--title", "Unpublished samples by condition"])
        result["subset"] = inspect(subset / "atlas.svg", None,
                                  ["19 samples / 9 participants", "5 samples / 5 participants",
                                   "24 samples / 14 participants", "Mapped count unavailable"])
        result["subset_sample_counts"] = {"control": 19, "active_or_treated": 5, "total": 24}
        result["donors_in_text"] = 271
        result["discrepancy"] = "Supplementary Table 1 sums to 270 donors. The paper narrative reports 271."
        long_name = "A & B <β> " + "W"*100
        write(root / "stress.tsv", [HEADER, ROWS[0], ["query", long_name, "Colon "*28, "Synthetic", 800, 18, 10, 500], ROWS[2]])
        stress = run(a, root, "stress", "stress.tsv", ["--palette", "violet", "--title", "Validation "*16,
                     "--method", "Synthetic "*18, "--source", "Synthetic"])
        result["stress"] = inspect(stress / "atlas.svg", None, [long_name, "62.5% of query"])
        run(a, root, "missing", "missing.tsv", code=3)
        run(a, root, "mismatch", "summary.tsv", [*general, "--study-totals", "1596203,688,271"], code=2)
        result["diagnostics"] = {"missing": 3, "mismatch": 2}
    with a.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print("PASS", result["overview"], result["ledger"], result["stress"])


if __name__ == "__main__":
    main()
