# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate supplied local P160 and P094 sources. Writes extracted assay subsets under --out."""
import argparse
import csv
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
PINS = {
    "heart": "99a9b2c8e0f839083fbab0c93d2883f72cf0f44b61c8d34079ba0a158bbdd9f9",
    "script": "40a406bc01cd11b3721afd342c2c9ceda5bdac315fe2063085047625bc4daf45",
    "notebook": "151b41f0a99948a8dcaa8d63a365199f71d53dea56f040aef502e54b2fd43603",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tsv(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check_svg(folder, profile):
    data = tsv(folder / "heatmap.tsv")
    rows = tsv(folder / "rows.tsv")
    cols = [r["display"] for r in tsv(folder / "columns.tsv")]
    root = ElementTree.parse(folder / "heatmap.svg").getroot()
    require(root.get("data-profile") == profile, "wrong panel")
    matrix = root.find("./{*}g[@id='matrix']")
    blocks = matrix.findall("./{*}g")
    require(len(blocks) == len(data) == len(rows) and len(data[0]) == len(cols) + 1, "SVG size")
    for i, (block, row, label) in enumerate(zip(blocks, data, rows), 1):
        require(block.get("data-gene") == row["gene"] == label["gene"], "row mismatch")
        require(block.get("data-gap-after") == str(label["gap_after"] == "1").lower(), "gap mismatch")
        cells = block.findall("./{*}rect")
        require(len(cells) == len(cols), "cell count")
        for j, (cell, col) in enumerate(zip(cells, cols), 1):
            require(cell.get("data-column") == str(j) and cell.get("data-row") == str(i)
                    and cell.get("data-group") == col and float(cell.get("data-value")) == float(row[col])
                    and re.fullmatch("#[a-fA-F0-9]{6}", cell.get("fill")), "wrong SVG value or color format")
    return len(blocks) * len(cols)


def preview_rows(cells, i):
    # Display padding and HTML entities come from IRdisplay. Ignore the auto-suffixed X field.
    raw = next("".join(v["data"]["text/html"]) for v in cells[i]["outputs"] if "text/html" in v.get("data", {}))
    names = re.findall(r"<th scope=col>(.*?)</th>", raw.split("</tr>")[0])
    table = []
    for tr in re.findall(r"<tr>(.*?)</tr>", raw.split("<tbody>")[1], re.S):
        fields = [html.unescape(s).strip() for s in re.findall(r"<td>(.*?)</td>", tr, re.S)]
        table.append(dict(zip(names, fields, strict=True)))
    require(len(table) == 6, "incomplete notebook preview")
    return table


def preview(args, cells, profile, left, right):
    # This exercises identifiers and visible marker statistics only. Two artificial
    # numeric columns allow the plotting workflow to run. They are not observations.
    raw, top = preview_rows(cells, left), preview_rows(cells, right)
    items = raw + top
    groups = sorted({r["cluster"] for r in items})
    require(len(groups) == 2 and groups[0] == top[0]["cluster"], "unexpected clusters")
    root = args.out / ("preview-" + profile)
    root.mkdir()
    ids = list(dict.fromkeys(r["gene"] for r in items))
    (root / "cells.tsv").write_text("cell\ttype\n" + "".join(
        f"c{i}\t{g}\n" for i, g in enumerate(groups)), encoding="utf-8")
    (root / "matrix.tsv").write_text("gene\tc0\tc1\n" + "".join(
        f"{key}\t{i % 2}\t{1 - i % 2}\n" for i, key in enumerate(ids)), encoding="utf-8")
    with (root / "markers.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=["gene", "cluster", "p_val_adj", "avg_log2FC"],
                                delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(items)
    output = root / "comparison"
    subprocess.run([args.java, "-jar", args.jar, "seurat-groups", "heatmap", "--profile", profile,
                    "--matrix", root / "matrix.tsv", "--cells", root / "cells.tsv", "--group-by", "type",
                    "--markers", root / "markers.tsv", "--out", output, "--no-log", "--no-config"],
                   check=True, timeout=120)
    selected = tsv(output / "memberships.tsv")
    expected = [r for r in top + raw if float(r["p_val_adj"]) < 0.05 and float(r["avg_log2FC"]) > 1]
    require([(r["gene"], r["cluster"]) for r in selected] ==
            [(r["gene"], r["cluster"]) for r in expected], "marker order")
    require([r["gene"] for r in selected[:6]] == [r["gene"] for r in top], "selected head")
    return dict(notebook_cells=[left, right], visible=len(items), selected=len(selected),
                printed_top_rows=6, differing_X=sum(r["X"] != r["gene"] for r in items))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "java", "rscript", "out", *PINS):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    for key, expected in PINS.items():
        require(sha(getattr(args, key)) == expected, "restore pinned " + key)
    args.out.mkdir(mode=0o700)
    before = sha(args.jar)
    report = dict(jar_sha256=before, inputs=PINS, svg_values={}, previews={},
                  warning="P094 previews check marker handling only. All P094 matrices are synthetic.")
    for task, extra in (("heart_heatmap", [args.heart]), ("heatmap", [])):
        folder = args.out / task
        subprocess.run([args.rscript, "--vanilla", HERE / (task + ".R"), args.java, args.jar,
                        *extra, folder], check=True, timeout=600)
        report[task] = tsv(folder / "checks.tsv")
        for row in report[task]:
            name = row.get("panel", row.get("profile"))
            report["svg_values"][name] = check_svg(folder / name, row.get("profile", "heart"))
    require(report["svg_values"] == dict(D=45, E=36, positional=156, granular=476), "panel sizes")
    cells = json.loads(args.notebook.read_text(encoding="utf-8"))["cells"]
    for profile, i, j in (("positional", 546, 549), ("granular", 575, 588)):
        report["previews"][profile] = preview(args, cells, profile, i, j)
    require(sha(args.jar) == before, "changed JAR")
    (args.out / "report.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(report["warning"])


if __name__ == "__main__":
    main()
