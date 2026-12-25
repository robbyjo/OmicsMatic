# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged mass-kde2d command to both reference.R engines."""
import argparse
import base64
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_plot(path, count, size):
    svg = ET.parse(path).getroot()
    require(svg.tag.endswith("}svg"), "expected SVG")
    text = " ".join(svg.itertext())
    require(str(count) + " of " + str(size) + " selected" in text, text[:150])
    images = svg.findall(".//{*}image")
    require(images, "missing heatmap")
    for node in images:
        url = node.get("href", node.get("{http://www.w3.org/1999/xlink}href", ""))
        require(url.startswith("data:image/png;base64,"), "external image")
        raw = base64.b64decode(url.split(",")[1], validate=True)
        require(raw.startswith(b"\x89PNG\r\n\x1a\n"), "invalid heatmap")
        if node is images[0]:
            require(raw[16:24] == (100).to_bytes(4, "big") * 2, "heatmap shape")


def run(java, jar, study, reference, work):
    work.mkdir()
    require(hashlib.sha256(study.read_bytes()).hexdigest() ==
            "870791128d7a49a9cd3e751f8a444f6bff84f3968776b708888696dd5eee8c86", "study checksum")
    data = rows(study)
    sizes = collections.Counter(row["hub"] for row in data)
    require(sizes == {"naive": 4027, "flu_intravascular": 37462}, sizes)
    result = {"runtime": (reference/"versions.txt").read_text().splitlines(),
              "points": len(data), "engines": {}, "selected": {}, "different_calls": {}}
    for engine in ["archive", "installed"]:
        result["engines"][engine] = {"compared": {}, "max_absolute_errors": {}, "matched_calls": 0}

    def compare(key, observed, expected):
        a, b = float(observed), float(expected)
        require(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-16),
                (case, engine, hub, key, a, b))
        errors = report["max_absolute_errors"]
        errors[key] = max(errors.get(key, 0.0), abs(a-b))
        counts = report["compared"]
        counts[key] = counts.get(key, 0) + 1

    def invoke(name, source, *opts, code=0):
        dest = work/name
        cmd = [java, "-Djava.awt.headless=true", "-jar", jar, "mass-kde2d",
               "--input", source, "--out", dest, "--x", "X", "--y", "Y", *opts]
        proc = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        require(proc.returncode == code, (name, proc.returncode, proc.stderr[-500:]))
        require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == code, name)
        warning = (dest/"WARNINGS.md").read_text(encoding="utf-8")
        tag = {0: "grid-to-point", 2: "FAIL2", 3: "SKIP3"}[code]
        require(tag in proc.stderr and tag in warning, (name, warning))
        if code:
            require(not list(dest.glob("*.tsv")) and not list(dest.glob("*.svg")), "partial output")
        return dest

    for profile in ["display", "core"]:
        calls = {}
        for method in ["nearest", "bilinear"]:
            case = profile + "-" + method
            dest = invoke(case, study, "--group", "hub", "--id", "id", "--profile", profile,
                          "--assign", method, "--plot", "true")
            summary = rows(dest/"summary.tsv")
            points = rows(dest/"points.tsv")
            grid = rows(dest/"grid.tsv")
            plots = rows(dest/"plots.tsv")
            require([s["group"] for s in summary] == list(sizes) == [p["group"] for p in plots], case)
            require(len(points) == len(data) and len(grid) == 10000*len(summary), case)
            for i, (s, a) in enumerate(zip(data, points), 1):
                require([a["row"], a["group"], a["id"], float(a["x"]), float(a["y"])] ==
                        [str(i), s["hub"], s["id"], float(s["X"]), float(s["Y"])], (case, i))
                require(a["selected"] in ("true", "false"), (case, i))
            calls[method] = {}
            result["selected"][case] = {}
            for k, s in enumerate(summary):
                hub = s["group"]
                obs = [r for r in points if r["group"] == hub]
                calls[method][hub] = [r["selected"] for r in obs]
                count = calls[method][hub].count("true")
                require(int(s["selected"]) == count and int(s["points"]) == sizes[hub], case)
                result["selected"][case][hub] = dict(count=count, cutoff=float(s["cutoff"]))
                check_plot(dest/plots[k]["file"], count, sizes[hub])
                for engine, report in result["engines"].items():
                    prefix = engine + "-" + hub + "-"
                    table = rows(reference/(prefix + method + ".tsv"))
                    ref, = rows(reference/(prefix + method + "-summary.tsv"))
                    raw = rows(reference/(prefix + "grid.tsv"))
                    require(len(table) == len(obs) and len(raw) == 10000, prefix)
                    compare("cutoff", s["cutoff"], ref[profile])
                    for axis in ["x", "y"]:
                        compare("bandwidth", s["h"+axis], ref["h"+axis])
                        compare("sigma", s["sigma_"+axis], float(ref["h"+axis])/4)
                    for j, b in enumerate(raw):
                        a = grid[k*10000+j]
                        require(a["group"] == hub and int(a["ix"]) == j%100+1 and int(a["iy"]) == j//100+1, j)
                        for key in ("x", "y", "density"):
                            compare("grid_"+key, a[key], b[key])
                    for a, b in zip(obs, table):
                        require(a["id"] == b["id"], (case, a["id"]))
                        compare("point_density", a["density"], b["density"])
                        require(a["selected"] == b[profile].lower(), (case, a["id"], a["density"], b["density"]))
                        report["matched_calls"] += 1
        result["different_calls"][profile] = {
            hub: sum(a != b for a, b in zip(calls["nearest"][hub], calls["bilinear"][hub]))
            for hub in sizes}
    bad = work/"flat.tsv"
    bad.write_text("X\tY\thub\n1\t2\ta\n2\t1\ta\n1\t1\tb\n1\t3\tb\n")
    invoke("flat", bad, "--group", "hub", "--plot", "true", code=2)
    invoke("missing", work/"absent.tsv", code=3)
    result.update(negative_controls=2, verified_plots=8)
    (work/"summary.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(result["different_calls"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("study", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--java", default="java")
    a = parser.parse_args()
    try:
        run(a.java, a.jar, a.study, a.reference, a.work)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Check Java and prepare the study and R reference files. {exc}\n")
    except (OSError, ValueError, KeyError, ET.ParseError) as exc:
        parser.exit(2, f"FAIL2. Inspect inputs and comparison details. {exc}\n")
