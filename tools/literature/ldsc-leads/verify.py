"""Compare h2-leads with R, R042 Table S3 and the vector artwork in Supplementary Figure 1."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

import openpyxl
from pypdf import PdfReader

HERE = Path(__file__).resolve().parent
COUNT = "n_independent_leads"
FIELDS = ["study", "trait", COUNT, "h2_obs", "h2_obs_se", "group"]


def check(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def load(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def inputs(refs, directory):
    book = openpyxl.load_workbook(refs / "tables.xlsx", read_only=True, data_only=True)

    def sheet(num):
        data = book["Table S" + str(num)].values
        headers = next(data)
        return [dict(zip(headers, row, strict=True)) for row in data if any(v is not None for v in row)]

    traits, data = sheet(1), sheet(3)
    book.close()
    known = {(r["trait"], r["group"]) for r in traits}
    check(len(known) == len(traits) == len(data) == 249, "R042 trait inventory")
    check(known == {(r["trait"], r["group"]) for r in data}, "S1 and S3 membership")
    check({r["study"] for r in data} == {"meta_EUR"}, "Unexpected study")
    check(len({r["group"] for r in data}) == 18, "Trait groups")
    check(len({r["trait"] for r in data}) == 249, "Trait identifiers")
    table = [{k: row[k] for k in FIELDS} for row in data]
    for row in table:
        check(int(row[COUNT]) == row[COUNT], row["trait"])
        row[COUNT] = int(row[COUNT])
    write(directory / "table.tsv", FIELDS, table)
    return data


def artwork(refs, directory, data):
    # The pinned page contains vector segments. Use the graph's axis grid lines,
    # independently of the workbook, to decode the point centers and half widths.
    page = PdfReader(refs / "methods.pdf").pages[6]
    label = " ".join(page.extract_text().split())
    check("95% confidence intervals" in label and "± 1 SE" in label, "Expected caption and title")
    stream = " ".join(page.get_contents().get_data().decode("latin1").split())
    lines = re.findall(r"([\d.]+) ([\d.]+) m ([\d.]+) ([\d.]+) l", stream)
    vertical = [(float(x), float(y), float(v)) for x, y, u, v in lines if x == u and y != v]
    horizontal = [(float(x), float(y), float(u)) for x, y, u, v in lines if x != u and y == v]
    xgrid = [x for x, y, v in vertical if y == 103.1 and v == 486.21]
    ygrid = [y for x, y, u in horizontal if x == 35.5 and u == 499.02]
    check(xgrid[-3:] == [181.31, 332.1, 482.89], "Count ticks at 200, 400, 600")
    check(ygrid[-6:] == [114.1, 186.93, 259.77, 332.6, 405.43, 478.26], "Heritability ticks")

    def count(x):
        return 200 + (x - xgrid[-3]) * 400 / (xgrid[-1] - xgrid[-3])

    def estimate(y):
        return (y - ygrid[-6]) * .25 / (ygrid[-1] - ygrid[-6])

    # All 249 bars have distinct (estimate, SE) pairs at the resolution
    # of the workbook. Do not match by row position or assumed lead count.
    bars = [(count(x), estimate(top), estimate(bottom))
            for x, top, bottom in vertical if top - bottom > 2]
    check(len(bars) == 249, "Point bar inventory")
    recovered = {}
    errors, distances = [], []
    for x, top, bottom in bars:
        center, half = (top + bottom) / 2, (top - bottom) / 2
        matches = [r for r in data if abs(r["h2_obs"] - center) < 2e-5
                   and abs(r["h2_obs_se"] - half) < 2e-5]
        check(len(matches) == 1, ("Ambiguous bar", x, center, half))
        r, = matches
        check(r["trait"] not in recovered, "Duplicate trait")
        errors.append(max(abs(r["h2_obs"] - center), abs(r["h2_obs_se"] - half)))
        distances.append(abs(x - round(x)))
        recovered[r["trait"]] = round(x)
    check(max(distances) < .03, "Unresolved integer lead count")
    figure, differences = [], []
    for r in data:
        name = r["trait"]
        n = recovered[name]
        figure.append({k: n if k == COUNT else r[k] for k in FIELDS})
        differences.append(dict(trait=name, table_leads=int(r[COUNT]), figure_leads=n,
                                figure_minus_table=n-int(r[COUNT])))
    write(directory / "figure.tsv", FIELDS, figure)
    write(directory / "counts.tsv", list(differences[0]), differences)
    changes = Counter(r["figure_minus_table"] for r in differences)
    check(changes[0] == 50 and min(changes) == 0 and max(changes) == 12
          and sum(k*v for k, v in changes.items()) == 832, "Lead count differences")

    # The confidence polygon is in page coordinates. The fitted line uses
    # the scaled figure coordinates (see the PDF's cm transform).
    chunks = stream.split(" cm ")
    line, = [c for c in chunks if c.startswith("56.91 129.23 m ")]
    polygon, = [c for c in chunks if " sc /Gs1 gs 124.845 " in c]
    pairs = r"([\d.]+) ([\d.]+) [ml]"
    trend = [(count(float(x)), estimate(float(y))) for x, y in re.findall(pairs, line)]
    vertices = [(count((float(x)-72)/.9285714), estimate((float(y)-196.2954)/.9285714))
                for x, y in re.findall(pairs, polygon.split(" sc /Gs1 gs ")[1])]
    check(len(trend) == 80 and len(vertices) == 160, "Fitted curve inventory")
    coordinates = list(zip(trend, vertices[:80], reversed(vertices[80:]), strict=True))
    return coordinates, dict(bars=len(bars), groups=18, one_se_max_abs_error=max(errors),
                             max_distance_to_integer=max(distances), figure_minus_table=dict(sorted(changes.items())))


def compare_tables(dest, oracle, source, bars):
    worst = 0.0
    for name in ("summary", "points", "curve"):
        expected = load(oracle / (name + ".tsv"))
        measured = load(dest / (name + ".tsv"))
        for left, right in zip(expected, measured, strict=True):
            for key, value in left.items():
                if key == "trait":
                    check(value == right[key], "Trait reordering")
                else:
                    delta = abs(float(right[key]) - float(value))
                    check(delta < 1e-11, (name, key, value, right[key]))
                    worst = max(worst, delta)
    summary, = load(dest / "summary.tsv")
    check([summary[k] for k in ("study", "traits", "groups", "bars")] ==
          ["meta_EUR", "249", "18", bars], "Summary fields")
    for left, right in zip(source, load(dest / "points.tsv"), strict=True):
        for k in FIELDS:
            if k in ("h2_obs", "h2_obs_se", COUNT):
                check(float(left[k]) == float(right[k]), k)
            else:
                check(left[k] == right[k], k)
    means = {r["group"]: float(r["mean_h2"]) for r in load(dest / "groups.tsv")}
    check(len(means) == 18, "Missing group means")
    for r in source:
        check(abs(means[r["group"]] - float(r["group_mean_h2"])) < 1e-12, r["group"])
    svg = ET.parse(dest / "plot.svg")
    points = svg.findall(".//{http://www.w3.org/2000/svg}circle")
    check(len(points) == 249 and {p.get("data-trait") for p in points} ==
          {r["trait"] for r in source}, "Plotted trait inventory")
    return dict(max_abs_error_vs_R=worst, summary=summary)


def run(args, refs, directory, report):
    data = inputs(refs, directory)
    coordinates, report["artwork"] = artwork(refs, directory, data)
    report["inputs"] = {name: sha(directory / name) for name in ("table.tsv", "figure.tsv", "counts.tsv")}
    for key in ("table", "figure"):
        infile = directory / (key + ".tsv")
        source = load(infile)
        for row, s in zip(source, data, strict=True):
            check(row["trait"] == s["trait"], "Trait order")
            row["group_mean_h2"] = s["group_mean_h2"]
        oracle = directory / ("R-" + key)
        oracle.mkdir()
        r = subprocess.run([args.rscript, "--vanilla", HERE / "compare.R", infile, oracle],
                           cwd=directory, capture_output=True, timeout=120)
        check(r.returncode == 0, r.stderr[-800:])
        report["R"] = r.stdout.decode().strip()
        for bars in ("se", "ci95"):
            case = key + "-" + bars
            dest = directory / case
            j = subprocess.run([args.java, "-jar", args.jar, "ldsc-tools", "h2-leads", "--input", infile,
                                "--bars", bars, "--out", dest], cwd=directory, capture_output=True, timeout=120)
            check(j.returncode == 0, j.stderr[-600:])
            check(json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0, case)
            check(b"correlated" in j.stderr and b"95%" in (dest / "WARNINGS.md").read_bytes(), case)
            report["cases"][case] = compare_tables(dest, oracle, source, bars)
            report["products"][case] = {p.name: sha(p) for p in sorted(dest.iterdir())
                                        if p.suffix in (".tsv", ".svg")}
            if key == "figure" and bars == "se":
                dx, dy = [], []
                for path, row in zip(coordinates, load(dest / "curve.tsv"), strict=True):
                    for (x, y), column in zip(path, ("fitted", "upper_95", "lower_95"), strict=True):
                        dx.append(abs(x-float(row[COUNT])))
                        dy.append(abs(y-float(row[column])))
                check(max(dx) < .03 and max(dy) < 1e-5, "Fitted curve or mean interval mismatch")
                report["artwork"].update(grid_points=len(coordinates),
                                         curve_max_abs_x=max(dx), curve_max_abs_y=max(dy))
    if args.examples:
        args.examples.mkdir()
        for name in report["inputs"]:
            shutil.copyfile(directory / name, args.examples / name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path, help="New comparison JSON")
    p.add_argument("--examples", type=Path, help="New directory for table.tsv, figure.tsv and counts.tsv")
    p.add_argument("--refs", type=Path, help="Optional directory containing the exact pinned source files")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--java", default="java")
    args = p.parse_args()
    args.jar = args.jar.resolve(strict=True)
    pins = json.loads((HERE / "references.json").read_bytes())
    report = dict(jar_sha256=sha(args.jar), references=pins, cases={}, products={})
    with tempfile.TemporaryDirectory() as scratch:
        directory = Path(scratch)
        refs = args.refs.resolve() if args.refs else directory
        for name, meta in pins.items():
            file = refs / name
            if not args.refs:
                with urllib.request.urlopen(meta["url"], timeout=120) as stream:
                    file.write_bytes(stream.read(meta["bytes"] + 1))
            check(file.stat().st_size == meta["bytes"] and sha(file) == meta["sha256"],
                  "Restore pinned " + name)
        check("10.1038/s41586-026-10532-5" in (refs / "study.xml").read_text(encoding="utf-8"),
              "Unexpected article")
        run(args, refs, directory, report)
    check(sha(args.jar) == report["jar_sha256"], "JAR changed")
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
