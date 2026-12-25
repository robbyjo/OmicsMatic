# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java selections and rendered geometry to original jtools layer data."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import check_figures


def require(condition, error):
    if not condition:
        raise ValueError(error)


def read(file):
    with file.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def svg_check(file, table, reference):
    svg = ET.parse(file).getroot()
    low = min(reference, min(float(x["lower"]) for x in table))
    high = max(reference, max(float(x["upper"]) for x in table))

    def check_x(x, value):
        expected = 356 + 560*(float(value)-low)/(high-low)
        require(abs(float(x)-expected) < .001, (file, x, expected))

    baseline = svg.find(".//*[@id='reference']")
    check_x(baseline.attrib["d"].split()[0][1:], reference)
    points = svg.findall(".//*[@data-term]")
    require(len(points) == len(table), file)
    positions = {}
    for group in points:
        term = group.attrib["data-term"]
        path = group.find("{*}path").get("d")
        endpoints = re.fullmatch(r"M([^ ]+) (\d+)H([^M]+)M.*", path)
        transform = group.find("{*}g").get("transform")
        center = re.fullmatch(r"translate\(([^ ]+) (\d+)\)", transform)
        require(endpoints and center and center[2] == endpoints[2], (path, transform))
        positions[term] = (center[1], endpoints[1], endpoints[3], int(center[2]))
    for r in table:
        x, left, right, y = positions[r["term"]]
        check_x(x, r["estimate"])
        check_x(left, r["lower"])
        check_x(right, r["upper"])
        for other in table:
            if int(other["y"]) > int(r["y"]):
                require(positions[other["term"]][-1] < y, "out-of-order mark")
    return len(table)


def run(java, jar, inputs, references, work):
    check_figures.verify(inputs)
    selections = check_figures.terms(inputs)
    work.mkdir()
    result = {"references": {}, "points": 0, "panels": {}, "negative_controls": 2}
    for ref in references:
        versions = {r["package"]: r["version"] for r in read(ref/"versions.tsv")}
        name = versions["jtools"]
        require(name not in result["references"], "Supply distinct jtools versions")
        result["references"][name] = {"versions": versions, "extra_fit": read(ref/"extra-fit.tsv")[0]}
    require(set(result["references"]) == {"2.3.0", "2.3.2"}, "Expected both reference releases")

    def invoke(target, command, *flags, expected=0):
        dest = work/target
        p = subprocess.run([java, "-jar", jar, *command, *flags, "--out", dest],
                           capture_output=True, encoding="utf-8", errors="replace")
        require(p.returncode == expected, (target, p.returncode, p.stderr[-500:]))
        require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == expected, target)
        if expected:
            tag = {2: "FAIL2", 3: "SKIP3"}[expected]
            require(tag in p.stderr and tag in (dest/"WARNINGS.md").read_text(), tag)
            require(not list(dest.glob("*.tsv")) and not list(dest.glob("*.svg")), "partial plot")
        return dest

    plot = ["jtools", "plot-summs"]

    def panel(name, table, *args):
        dst = invoke(name, plot, "--input", table, *args)
        data = read(dst/"plot.tsv")
        labels = [(r["term"], r["label"]) for r in data]
        selection_key = name.replace("-exp", "-main")
        if selection_key in selections:
            require(labels == selections[selection_key], name + " differs from the released script")
        if name.endswith("-range"):
            require(data[-1]["y"] == data[-2]["y"] == "1", name)
        result["points"] += svg_check(dst/"plot.svg", data, int(name.endswith("-exp")))
        errors = {}
        for directory, version in zip(references, result["references"]):
            target = read(directory/(name+".tsv"))
            require(len(target) == len(data), name)
            maxima = {}
            for a, b in zip(data, target):
                require(all(a[k] == b[k] for k in ("term","label","y")), (name, a, b))
                for k in ("estimate", "se", "lower", "upper"):
                    x, y = float(a[k]), float(b[k])
                    limit = 1e-11 if name == "extra" else 1e-5
                    require(math.isfinite(x) and abs(x-y) < limit, (name, k, x, y))
                    maxima[k] = max(maxima.get(k, 0), abs(x-y))
            errors[version] = maxima
        result["panels"][name] = {"coefficients": len(data), "rows": len(set(r["y"] for r in data)),
                                  "max_absolute_errors": errors}

    for key in ("wgs", "ffpe"):
        source = invoke(key, ["study-regression", "betareg"], "--input", inputs/(key+".txt"), "--profile", key)
        coefs = source/"coefficients.tsv"
        require(len(read(coefs)) == {"wgs": 35, "ffpe": 15}[key], key)
        for view in ("main", "range", "full"):
            panel(key+"-"+view, coefs, "--profile", key, "--view", view)
        panel(key+"-exp", coefs, "--terms", references[0]/(key+"-terms.tsv"), "--exp", "true", "--level", ".90")
    # This input is supplied by the R fit. Only its coefficient display is native.
    panel("extra", references[0]/"extra-coefficients.tsv", "--terms", references[0]/"extra-terms.tsv")
    invoke("absent", plot, "--input", work/"absent.tsv", expected=3)
    invoke("wrong-profile", plot, "--input", work/"ffpe"/"coefficients.tsv", "--profile", "wgs", expected=2)
    (work/"summary.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print("Compared", result["points"], "coefficient marks to both versions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["jar", "inputs", "current", "archive", "work"]:
        parser.add_argument(name, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    try:
        run(args.java, args.jar, args.inputs, [args.current, args.archive], args.work)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Supply Java, verified inputs and both R output folders. {exc}\n")
    except (OSError, ValueError, KeyError, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Inspect the input tables and plot differences. {exc}\n")
