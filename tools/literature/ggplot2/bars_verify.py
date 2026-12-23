#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both ggplot2 bar modes with original R layers and archived P073 digests."""
import argparse
import csv
import hashlib
import json
import math
import struct
import subprocess
from pathlib import Path

from bars_study import DOCS, prepare

control = """x\th\tg\tpanel\tw
2\t3\tB\tA\t1.5
2\t-2\tA\tA\tNA
2\t6\tC\tA\t2.5
6\t-4\tB\tA\t-1
6\t-1\tC\tA\t0
6\t2\tA\tA\t3
3\t2\tC\tB\t2
3\t4\tA\tB\t3
7\t-3\tA\tB\t5
7\t-2\tB\tB\t4
7\t1\tC\tB\t1
2\t1\tB\tA\t1
"""
zero = """k\th\tg
A\t0\tB
A\t0\tA
B\t0.000000001\tA
B\t0.000000003\tB
C\t1\tA
"""

COMMON = [
    "--x", "cell", "--x-order", "appearance", "--fill", "category",
    "--fill-levels", "1,2,3,4,>=5", "--fill-values", "#ADD8E6,#BFEFFF,#B2DFEE,#9AC0CD,#68838B",
    "--position", "fill", "--total-points", "true", "--total-label", "Number of sGenes",
    "--total-breaks", "0,300,600,900,1200,1500", "--x-label", "Cell type",
    "--y-label", "Proportion of sGenes", "--fill-label", "Independent sQTLs",
    "--title", "Independent sQTLs by blood cell type", "--width", "1200", "--height", "680",
]
CASES = {
    "signed": "col --x x --y h --fill g",
    "reverse": "col --x x --y h --fill g --position fill --reverse-stack true",
    "identity": "col --x x --y h --fill g --position identity",
    "dodge": "col --x x --y h --fill g --position dodge --bar-width 0.8",
    "faceted": "col --x x --y h --fill g --facet panel",
    "weighted": "bar --x x --fill g --weight w",
    "count": "bar --x x --position identity",
    "zero": "col --x k --y h --fill g --position fill",
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(actual, expected):
    a, b = read(actual), read(expected)
    assert len(a) == len(b) > 0, (actual, len(a), len(b))
    worst, fields, missing = 0, 0, 0
    for i, (row, ref) in enumerate(zip(a, b), 1):
        for key, value in ref.items():
            got = row[key.removesuffix("_hex")]
            where = (actual, i, key, got, value)
            if key in ("PANEL", "group", "fill_hex", "colour_hex") or "NA" in (value, got):
                assert got == value, where
                missing += value == "NA"
            else:
                error = abs(float(got) - float(value))
                assert error <= 1e-11, where
                worst = max(error, worst)
            fields += 1
    return dict(rows=len(a), fields=fields, undefined=missing, max_abs=worst,
                actual=sha(actual), reference=sha(expected))


def native(args, dest, source, version, options, expected=0):
    cmd = [args.java, "-jar", args.jar, "ggplot2", "render", "--input", source,
           "--geom", *options, "--stat-version", version, "--out", dest]
    proc = subprocess.run(cmd, capture_output=True, timeout=120)
    assert proc.returncode == expected, (cmd, proc.stderr[-1200:])
    if expected:
        code = b"SKIP3" if expected == 3 else b"FAIL2"
        assert code in proc.stderr and code in (dest / "WARNINGS.md").read_bytes()
        for name in ("figure.png", "layer.tsv", "layer-2.tsv", "bars.tsv"):
            assert not (dest / name).exists()
        return
    raw = (dest / "figure.png").read_bytes()
    assert raw[:8] == b"\x89PNG\r\n\x1a\n"
    assert struct.unpack(">II", raw[16:24]) == ((1200, 680) if "--total-points" in options else (960, 640))
    layers = read(dest / "layer.tsv")
    bars = read(dest / "bars.tsv")
    assert len(layers) == len(bars) > 0
    for bar, layer in zip(bars, layers):
        for col in set(bar) & set(layer):
            assert bar[col] == layer[col], (col, bar, layer)
    return hashlib.sha256(raw).hexdigest()


def compare(args, data, study, version, library):
    target = args.out / version
    r = target / "reference"
    r.mkdir(parents=True)
    script = Path(__file__).with_name("bars_reference.R")
    subprocess.run([args.rscript, "--vanilla", script, library, version, data, r],
                   check=True, timeout=150)
    prior = json.loads((DOCS / ("PUBLIC-FIGURES-FINAL-" + version.replace(".", "") + ".json")).read_text())
    checks, pngs, pinned = {}, {}, {}
    for source in ("figure", "workbook"):
        keys = prior["comparisons"]["p073-" + source + "-compound"]["tables"]
        for i in (1, 2):
            name = source + f"-layer-{i}.tsv"
            pinned[name] = hashlib.sha256((r / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            assert pinned[name] == keys[f"layer-{i}.tsv"]["reference_sha256"], name
        for method, settings in (("rows", ["bar"]), ("weighted", ["bar", "--weight", "count"]),
                                 ("col", ["col", "--y", "count"])):
            name = source + "-" + method
            path = data / (source + ("-rows.tsv" if method == "rows" else ".tsv"))
            dest = target / name
            pngs[name] = native(args, dest, path, version, settings + COMMON)
            checks[name] = check(dest / "bars.tsv", r / (name + ".tsv"))
            checks[name + "-points"] = check(dest / "layer-2.tsv", r / (name + "-points.tsv"))
            points = read(dest / "layer-2.tsv")
            assert [p["x_level"] for p in points] == study["cells"]
            assert sum(float(p["total"]) for p in points) == study[source + "_total"]
            bars = read(dest / "bars.tsv")
            assert len(bars) == study["positive_bins"][source]
            assert sum(int(b["bar_rows"]) for b in bars) == len(read(path))
            assert not (dest / "WARNINGS.md").exists()
        assert len({pngs[source + "-" + m] for m in ("weighted","rows","col")}) == 1
    for name, spec in CASES.items():
        dest = target / name
        inputs = data / ("zero.tsv" if name == "zero" else "control.tsv")
        pngs[name] = native(args, dest, inputs, version, spec.split())
        checks[name] = check(dest / "bars.tsv", r / (name + ".tsv"))
        if name == "weighted":
            assert "missing weights" in (dest / "WARNINGS.md").read_text()
        if name == "zero":
            assert (dest / "WARNINGS.md").exists() == (version == "3.4.2")
    return dict(checks=checks, prior_sha256=pinned, png_sha256=pngs,
                fields=sum(c["fields"] for c in checks.values()),
                rows=sum(c["rows"] for c in checks.values()),
                max_abs=max(c["max_abs"] for c in checks.values()))


def main():
    if not __debug__:
        raise RuntimeError("Run without python -O to enable all comparisons.")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("archive","jar","lib342","lib403","out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    data = args.out / "inputs"
    jar = sha(args.jar)
    study = prepare(args.archive, DOCS / "P073-PLOTTED-COUNTS.tsv", data)
    for path, body in (("control.tsv",control), ("zero.tsv",zero)):
        (data / path).write_bytes(body.encode())
    versions = {v: compare(args, data, study, v, lib)
                for v, lib in [("3.4.2",args.lib342), ("4.0.3",args.lib403)]}
    for name, options, code in [("missing","bar --x x",3), ("extra","bar --x x --y h",2),
                                ("negative","col --x x --y h --position fill --total-points true",2),
                                ("scale","bar --x x --x-transform log10",2)]:
        path = data / ("missing.tsv" if code == 3 else "control.tsv")
        native(args, args.out / name, path, "4.0.3", options.split(), code)
    assert jar == sha(args.jar)
    result = dict(jar_sha256=jar, study=study, releases=versions, completed=28, fail2=3, skip3=1)
    (args.out / "checked.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print({v: (c["rows"],c["fields"],c["max_abs"]) for v,c in versions.items()})


if __name__ == "__main__":
    main()
