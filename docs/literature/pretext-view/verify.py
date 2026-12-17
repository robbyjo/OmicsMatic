"""Check the static P164 matrix display with published PretextView 0.2.5 source tables."""
import argparse
import base64
import csv
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import subprocess
import tempfile
import urllib.request
import xml.etree.ElementTree as ET

from PIL import Image

COMMIT = "1323a54a290e54eb39050c115f6d3dd91e5467a5"
BASE = f"https://raw.githubusercontent.com/sanger-tol/PretextView/{COMMIT}/"
DIGESTS = {
    "ColorMapData.cpp": "208f34af082e7790c0fde59983dd45e4df0b99a5344982fb41312cfdd5645638",
    "PretextView.cpp": "2c2441218aaf4d1a3bc5f6e57009700c349516a7bafe1166ab0026cc5aab4d18",
}
PALETTES = ("inferno", "black-body", "kindlmann")
CASES = (
    ("inferno", (0, 0.5, 1)),
    ("black-body", (0, 0.5, 1)),
    ("kindlmann", (0, 0.5, 1)),
    ("inferno", (0, 0, 1)),
    ("kindlmann", (0, 1, 1)),
    ("black-body", (0.125, 0.625, 0.875)),
    ("inferno", (0.5, 0.5, 0.5)),
    ("black-body", (0.25, 0.25, 0.25)),
)


def read(source, name):
    path = source / name
    if path.exists():
        data = path.read_bytes()
    else:
        with urllib.request.urlopen(BASE + name, timeout=45) as handle:
            data = handle.read(1_000_000)
    if hashlib.sha256(data).hexdigest() != DIGESTS[name]:
        raise ValueError(f"Source checksum mismatch for {name}")
    return data.decode("utf-8")


def byte_channel(token):
    # Round the upstream float literal to binary32, then quantize for an RGB8 image.
    value, = struct.unpack(">f", struct.pack(">f", float(token.strip().rstrip("f"))))
    return max(0, min(255, math.floor(255 * value + 0.5)))


def palettes(source):
    shader = read(source, "PretextView.cpp")
    assert "float bezier(float t)" in shader and "round(value * 0xFF)" in shader
    text = read(source, "ColorMapData.cpp")
    labels = re.findall(r'"([^"]+)"', text.split("Color_Map_Names[Number_of_Color_Maps]")[1])
    assert labels[:3] == ["Inferno", "Black Body", "Kindlmann"]
    section = text.split("Color_Map_Data[][768] = {")[1].split("};")[0]
    tables = re.findall(r"\{([^{}]+)\}", section)
    assert len(tables) == 31
    result = {}
    for name, table in zip(PALETTES, tables):
        channels = [byte_channel(v) for v in table.strip().rstrip(",").split(",")]
        assert len(channels) == 768
        result[name] = [tuple(channels[i:i+3]) for i in range(0, 768, 3)]
    return result


def index(level, controls):
    # Independent exact de Casteljau interpolation over rational control points.
    t = Fraction(level, 255)
    a, b, c = map(Fraction, controls)
    left = a + t * (b - a)
    right = b + t * (c - b)
    return math.floor(255 * (left + t * (right - left)) + Fraction(1, 2))


def f32(value):
    return struct.unpack(">f", struct.pack(">f", value))[0]


def shader_index(level, controls):
    # Force separate binary32 operations exactly as written in the 0.2.5 expression.
    t = f32(level / 255)
    u = f32(1 - t)
    basis = (f32(u * u), f32(2 * t * u), f32(t * t))
    value = 0
    for term, control in zip(basis, controls):
        value = f32(value + f32(term * f32(control)))
    return math.floor(f32(255 * value) + 0.5)


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "jar", "java", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Enable Python assertions for verification")
    if args.out.exists():
        raise FileExistsError(args.out)
    source = args.source.resolve()
    jar = args.jar.resolve()
    java = args.java.resolve()
    maps = palettes(source)
    report = {"jar_sha256": hashlib.sha256(jar.read_bytes()).hexdigest(),
              "upstream_sha256": DIGESTS, "commit": COMMIT, "cases": [],
              "scope": "Synthetic symmetric levels and source palette calculations. No GPU or study screenshot replay."}
    with tempfile.TemporaryDirectory() as temp:
        d = Path(temp)
        matrix = d / "levels.tsv"
        names = [f"B{i:03}" for i in range(256)]
        # Each row permutes all levels, including the endpoints. The map is symmetric.
        levels = [[(173 * (x + y) + 13) % 256 for x in range(256)] for y in range(256)]
        with matrix.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["bin", *names])
            for name, row in zip(names, levels):
                w.writerow([name, *row])

        def run(destination, path, *flags, expected=0):
            proc = subprocess.run(
                [java, "-jar", jar, "pretext-view", "render", "--input", path, "--out",
                 destination, *flags, "--no-config", "--no-log"], cwd=d,
                capture_output=True, timeout=60, text=True, errors="replace")
            assert proc.returncode == expected, (proc.returncode, proc.stderr[-500:])
            status = json.loads((destination / "analysis-status.json").read_bytes())
            assert status["exit_code"] == expected
            if expected:
                assert {p.name for p in destination.iterdir()} == {"analysis-status.json", "manifest.yaml", "WARNINGS.md"}
                assert ("SKIP3" if expected == 3 else "FAIL2") in proc.stderr
            return status["status"]

        for case, (palette, controls) in enumerate(CASES):
            out = d / f"run{case}"
            lo, mid, hi = map(str, controls)
            flags = ["--palette", palette, "--min", lo, "--mid", mid, "--max", hi] if case else []
            status = run(out, matrix, *flags)
            assert status == ("completed-with-warnings" if controls[0] == controls[2] else "completed")
            expected_indices = [shader_index(i, controls) for i in range(256)]
            exact = [index(i, controls) for i in range(256)]
            discrepancies = sum(a != b for a, b in zip(expected_indices, exact))
            if controls == (0.5, 0.5, 0.5):
                assert discrepancies == 29 and expected_indices.count(127) == 29
                assert "rounding" in (out / "WARNINGS.md").read_text(encoding="utf-8")
            else:
                assert discrepancies == 0
            colors = [maps[palette][i] for i in expected_indices]
            codes = ["#" + bytes(rgb).hex().upper() for rgb in colors]
            assert table(out / "axes.tsv") == [{"pixel": str(i), "bin": name} for i, name in enumerate(names)]
            assert table(out / "transfer.tsv") == [
                {"level": str(i), "cells": "256", "index": str(idx), "rgb": codes[i]}
                for i, idx in enumerate(expected_indices)]
            with Image.open(out / "matrix.png") as image:
                assert image.size == (256, 256) and image.mode == "RGB"
                pixels = image.tobytes()
            reference = b"".join(bytes(colors[level]) for row in levels for level in row)
            assert pixels == reference
            svg = ET.parse(out / "view.svg")
            href = svg.find(".//{*}image").attrib["{http://www.w3.org/1999/xlink}href"]
            assert base64.b64decode(href.split(",")[1], validate=True) == (out / "matrix.png").read_bytes()
            assert [r.attrib["fill"] for r in svg.findall(".//{*}rect") if r.attrib["width"] == "3"] == codes
            ticks = [t.text for t in svg.findall(".//{*}text") if t.text in names]
            assert ticks.count(names[0]) == ticks.count(names[-1]) == 2 and len(set(ticks)) == 32
            report["cases"].append({"palette": palette, "controls": controls, "index_checks": 256,
                                    "pixels": len(pixels) // 3, "rgb_sha256": hashlib.sha256(pixels).hexdigest(),
                                    "colors": len(set(colors)), "different_from_exact": discrepancies})
        bad = d / "asymmetric.tsv"
        bad.write_text("bin\tA\tB\nA\t0\t1\nB\t2\t0\n", encoding="utf-8")
        run(d / "invalid", bad, expected=2)
        run(d / "absent", d / "missing.tsv", expected=3)
        report["diagnostics"] = {"asymmetric": 2, "missing": 3}
    with args.out.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
