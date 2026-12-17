# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks of the native viewer with abstract synthetic coordinates."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET


def check(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def evaluate(args, root):
    path = root / "slide.tsv.gz"
    # Coincident points, edge coordinates, fractional QV and XML-sensitive labels.
    observations = [
        ("s&0", "A<1", 5, 12, 20), ("s1", "B", 5, 20, 19.9),
        ("s2", "A<1", 25, 100, 37), ("s3", "B", 20, 36, 0),
        ("s4", "C", 10, 60, 28), ("s5", "B", 25, 100, 24),
        ("s6", "A<1", 25.1, 50, 30), ("s7", "C", 200, 108, 18),
        ("s8", "B", 3, 10, 23),
    ]

    def write(rows):
        with gzip.open(path, "wt", encoding="utf8", newline="") as f:
            tsv = csv.writer(f, delimiter="\t")
            tsv.writerow(["cell_id", "qv", "x_location", "feature_name", "transcript_id", "y_location"])
            for key, feature, x, y, q in rows:
                tsv.writerow(["UNASSIGNED", q, x, feature, key, y])

    def launch(mode, *options, expected=0):
        out = root / mode
        proc = subprocess.run([args.java, "-Duser.language=de", "-Duser.country=DE",
                               "-jar", args.jar, "xenium-view", "map", "--input", path,
                               "--out", out, *options, "--no-config", "--no-log"],
                              cwd=root, capture_output=True, text=True, timeout=120)
        check(proc.returncode == expected, proc.stdout + proc.stderr)
        state = json.loads((out / "analysis-status.json").read_text())
        check(state["exit_code"] == expected, mode + " status")
        if expected:
            marker = {2: "FAIL2", 3: "SKIP3"}[expected]
            check(marker in proc.stderr and marker in (out / "WARNINGS.md").read_text(), mode + " warning")
            check(all(not (out / f).exists() for f in ("map.svg", "counts.tsv", "points.tsv")), mode + " partial")
        return out

    def verify(dest, features, bounds, low=False):
        xmin, ymin, xmax, ymax = bounds
        region = [r for r in observations if r[1] in features
                  and xmin <= r[2] <= xmax and ymin <= r[3] <= ymax]
        keep = [r for r in region if low or r[4] >= 20]
        total = Counter(r[1] for r in observations)
        high = Counter(r[1] for r in region if r[4] >= 20)
        grey = Counter(r[1] for r in region if r[4] < 20)
        shown = Counter(r[1] for r in keep)
        counts = table(dest / "counts.tsv")
        check([r["feature_name"] for r in counts] == features, "feature order")
        colors = {}
        for row in counts:
            feature = row["feature_name"]
            colors[feature] = row["color"]
            actual = [int(row[k]) for k in ("slide_total", "view_q20", "view_below_q20", "displayed")]
            check(actual == [total[feature], high[feature], grey[feature], shown[feature]], "feature counts")
        svg = ET.parse(dest / "map.svg")
        circles = svg.findall(".//{http://www.w3.org/2000/svg}circle")
        points = table(dest / "points.tsv")
        check(len(points) == len(keep) == len(circles), "point count")
        units = max((xmax - xmin) / 720, (ymax - ymin) / 460)
        # Transform independently about the midpoint of the window.
        midx, midy = (xmin + xmax) / 2, (ymin + ymax) / 2
        for row, circle, record in zip(points, circles, keep):
            key, feature, x, y, q = record
            check(row["transcript_id"] == circle.get("data-id") == key, "ID")
            check(row["feature_name"] == circle.get("data-feature") == feature, "label")
            check([float(row[k]) for k in ("x_location", "y_location", "qv")] == [x, y, q], "table values")
            color = colors[feature] if q >= 20 else "#9caab4"
            check(row["color"] == circle.get("fill") == color, "quality colour")
            check(math.isclose(float(circle.get("cx")), 420 + (x - midx) / units, abs_tol=1e-9), "x position")
            check(math.isclose(float(circle.get("cy")), 362 + (y - midy) / units, abs_tol=1e-9), "y position")
        ruler = svg.find(".//*[@id='scale']")
        check(math.isclose((float(ruler.get("x2")) - float(ruler.get("x1"))) * units,
                           float(ruler.get("data-um")), abs_tol=1e-9), "scale in micrometres")
        return len(points)

    launch("missing", expected=3)
    write(observations)
    whole = launch("whole")
    default = verify(whole, ["A<1", "B", "C"], (3, 10, 200, 108))
    options = ["--view", "5,12,25,100", "--genes", "B,A<1", "--show-low", "true"]
    roi = launch("region", *options)
    selected = verify(roi, ["B", "A<1"], (5, 12, 25, 100), True)
    repeat = launch("repeat", *options)
    for filename in ("map.svg", "counts.tsv", "points.tsv"):
        check((roi / filename).read_bytes() == (repeat / filename).read_bytes(), "unstable " + filename)
    write(observations + [observations[0]])
    failure = launch("duplicate", expected=2)
    check("Duplicate transcript_id" in (failure / "WARNINGS.md").read_text(), "duplicate reason")
    return dict(command="xenium-view", status="PASS", input_rows=len(observations),
                default_points=default, zoom_points=selected, repeat_byte_identical=True,
                duplicate_id=2, missing_input=3, scale_bars_checked=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    args.java = args.java.absolute()
    args.jar = args.jar.absolute()
    check(not args.out.exists(), "Choose a new report path")
    with tempfile.TemporaryDirectory(dir=args.source.absolute()) as work:
        report = evaluate(args, Path(work))
    with args.jar.open("rb") as f:
        report["jar_sha256"] = hashlib.file_digest(f, "sha256").hexdigest()
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
