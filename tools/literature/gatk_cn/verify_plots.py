# SPDX-License-Identifier: GPL-3.0-or-later
"""Check numeric drawing calls from GATK 4.1.9.0 and the independent review charts."""
import argparse
import csv
import hashlib
import json
import math
import struct
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

BASE = "https://raw.githubusercontent.com/broadinstitute/gatk/9d5727df8db3a475b1ba5f9bff6bc92a322f5633/src/"
PINS = {
    "CNVPlottingLibrary.R":
        "e052d8cde78a3f9de515ff8a24bdec6a27d7d10a71f1ef8a8c01548d8d6c7e51",
    "PlotModeledSegments.R":
        "40cb6c6417c8743e0c7a0807e5686646ad1f1798f6f4bd4cc0889b011f0b8cb6",
    "plotting-allelic-counts-out-of-dictionary-bounds.tsv":
        "ab0adfec2783098d608e30c9108de9bb28db1a33a60658d7e1d638300426dfa0",
    "plotting-allelic-counts-with-sample-name-mismatch.tsv":
        "1b66750355653548381ac781ba08b84efceaf6c35cb279dbe09bd68d38f6156a",
    "plotting-allelic-counts.tsv":
        "ff7e1a3fc8a10addaed8d5dfc885007b46fe80ae7a1661ead7354f1356519aa1",
    "plotting-copy-ratios-out-of-dictionary-bounds.tsv":
        "297e829f45509f702277c4e5d074153cc71c9417f8aaf42bddd03f903f12a3c0",
    "plotting-copy-ratios-with-missing-intervals.tsv":
        "f287037d95588554f6fd97fb05790d990b0a5d50d5aec4d69ab64346ac3f1d5f",
    "plotting-copy-ratios-with-sample-name-mismatch.tsv":
        "ffcf250136984625777c10b2728337c700c11c4383a03495e59886c6db66e92b",
    "plotting-copy-ratios.tsv":
        "05d786d2dc80b5e52358c9b7d5bc9eba4c708e0d906c62562ad819bc20ee4774",
    "plotting-modeled-segments-out-of-dictionary-bounds.seg":
        "373d958578208abe357249ca257b1abc8cef5d47ee85e391cec669c684aa0cd0",
    "plotting-modeled-segments-with-sample-name-mismatch.seg":
        "2f74e30cec62909cc18fa365f2d63a7d3a19c51daa97d89b952fee98af0847da",
    "plotting-modeled-segments-with-wrong-num-points-allele-fraction.seg":
        "5d182e85f4ba10de6ba273ff34c62b5c0e62106567ce34ffa00f13e8578aae84",
    "plotting-modeled-segments-with-wrong-num-points-copy-ratio.seg":
        "f8cd7b8bfa5372ab3b788105124a34d57ecccc6d85752e8b52ef23730096feef",
    "plotting-modeled-segments.seg":
        "38547a153d149b74f2daeb76b3ec52fff13d9ee4893aca9108a1dbf91e145f52",
    "plotting-sequence-dictionary-with-no-contigs-above-minimum-length.dict":
        "990d2b169f646bfac719775912c04b218e7a4cab60ec1707e48261bbf168cefa",
    "plotting-sequence-dictionary.dict":
        "13ef5f5071389ead4e4e8c186276ff2f569225588361699860a375d075229feb",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(directory, download):
    directory.mkdir(exist_ok=True, parents=True)
    for name, pin in PINS.items():
        path = directory / name
        if not path.exists() and download:
            prefix = "main" if name.endswith(".R") else "test"
            url = BASE + prefix + "/resources/org/broadinstitute/hellbender/tools/copynumber/plotting/" + name
            with urllib.request.urlopen(url, timeout=45) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != pin:
                raise ValueError(f"Source checksum mismatch for {name}")
            with path.open("xb") as target:
                target.write(data)
        if not path.is_file() or sha(path) != pin:
            raise ValueError(f"Missing or changed reference {path}. Use --download in a new directory.")


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(actual, expected, mapping=None):
    worst = 0
    for i, (a, e) in enumerate(zip(actual, expected, strict=True), start=1):
        for key, value in e.items():
            got = a[(mapping or {}).get(key, key)]
            if value == got:
                continue
            if key in ("value", "low", "median", "high", "maximum") and "NA" not in (value, got):
                error = abs(float(value) - float(got))
                if error <= 2e-14:
                    worst = max(error, worst)
                    continue
            raise ValueError(f"Row {i} in {e['track']}, {key} expected {value}, got {got}")
    return worst


def evaluate(args):
    d = args.references
    prepare(d, args.download)
    dest = args.out
    dest.mkdir(parents=True)
    driver = Path(__file__).with_name("plot_reference.R")
    defaults = dict(segments=d/"plotting-modeled-segments.seg", ratios=d/"plotting-copy-ratios.tsv",
                    hets=d/"plotting-allelic-counts.tsv", dictionary=d/"plotting-sequence-dictionary.dict")

    def launch(name, inputs, ceiling, expected=0):
        dst = dest / name
        cmd = [args.java, "-Djava.awt.headless=true", "-jar", args.jar, "gatk-tools",
               "--method", "plot-modeled-segments", "--no-config", "--no-log", "--out", dst,
               "--maximum-copy-ratio", ceiling]
        for key, path in inputs.items():
            if path:
                cmd.extend(["--sequence-dictionary" if key == "dictionary" else "--"+key, path])
        proc = subprocess.run(cmd, capture_output=True, timeout=120)
        if proc.returncode != expected:
            raise RuntimeError(f"{name} exited {proc.returncode}. {proc.stdout[-500:]} {proc.stderr[-500:]}")
        if json.loads((dst/"analysis-status.json").read_text(encoding="utf8"))["exit_code"] != expected:
            raise ValueError(name + " status mismatch")
        if expected:
            if list(dst.glob("segments.*")) or list(dst.glob("*.tsv")) or (dst/"work").exists():
                raise ValueError(name + " leaked partial results")
            if ("FAIL2" if expected == 2 else "SKIP3") not in (dst/"WARNINGS.md").read_text(encoding="utf8"):
                raise ValueError(name + " missing warning")
        return dst

    lines = defaults["dictionary"].read_text().splitlines()
    rev, subset, zero = dest/"reverse.dict", dest/"x.dict", dest/"zero.tsv"
    rev.write_text("\n".join([lines[0], *reversed(lines[1:])])+"\n")
    subset.write_text(lines[0]+"\n"+lines[2]+"\n")
    zero.write_text(defaults["hets"].read_text().replace("881918\t14\t21", "881918\t0\t0", 1))
    report = {}
    for name, changes, ceiling in [
        ("combined", {}, "4"), ("copy", {"hets": None}, "4"), ("alleles", {"ratios": None}, "4"),
        ("reordered", {"dictionary": rev}, "4"), ("subset", {"dictionary": subset}, "4"),
        ("auto", {}, "Infinity"), ("clipped", {}, "1"), ("zero", {"hets": zero}, "4"),
    ]:
        spec = {**defaults, **changes}
        dst = launch(name, spec, ceiling)
        ref = dest / (name+"-r")
        subprocess.run([args.rscript, "--vanilla", driver, d, spec["segments"], spec["ratios"] or "NONE",
                        spec["hets"] or "NONE", spec["dictionary"], "1000000", ceiling, ref],
                       check=True, timeout=90)
        draws, points = rows(dst/"source-draws.tsv"), rows(dst/"points.tsv")
        boxes, axes = rows(dst/"posteriors.tsv"), rows(dst/"axes.tsv")
        errors = [compare(draws, rows(ref/"draws.tsv")),
                  compare(boxes, rows(ref/"boxes.tsv"), {"start": "genome_start", "end": "genome_end"}),
                  compare(axes, rows(ref/"axes.tsv"))]
        recorded = [r for r in draws if r["draw"] == "OBSERVED"]
        compare(points, [{k: r[k] for k in ("track", "segment", "genome_position", "value")} for r in recorded])
        flags = Counter(f for r in points for f in r["status"].split("|"))
        if flags["ZERO_DEPTH"] != int(name == "zero") or flags["OUTSIDE_SEGMENT"] != (27 if spec["ratios"] else 0):
            raise ValueError(f"Unexpected flags for {name} {flags}")
        if name == "clipped" and not flags["ABOVE_MAX"]:
            raise ValueError("Missing clipping flag")
        visible = sum(r["status"] in ("OK", "OK|OUTSIDE_SEGMENT") for r in points)
        svg = ET.parse(dst/"segments.svg")
        if len(svg.findall(".//{http://www.w3.org/2000/svg}circle")) != visible:
            raise ValueError("SVG point count mismatch")
        png = (dst/"segments.png").read_bytes()
        if png[:8] != b"\x89PNG\r\n\x1a\n" or struct.unpack(">II", png[16:24]) != (3600, 1050*len(axes)):
            raise ValueError("Incorrect PNG dimensions")
        report[name] = dict(observations=len(points), draws=len(draws), draw_types=Counter(r["draw"] for r in draws),
                            boxes=len(boxes), axes=axes, max_absolute_error=max(errors), visible=visible, flags=flags)
    rejected = {}
    for name in PINS:
        if name.endswith(".R") or d/name in defaults.values():
            continue
        key = next(k for k, f in defaults.items() if name.startswith(f.stem+"-"))
        launch(name+"-invalid", {**defaults, key:d/name}, "4", 2)
        rejected[name] = 2
    launch("absent", {**defaults, "hets": dest/"not-provided.tsv"}, "4", 3)
    result = dict(cases=report, rejected=rejected, missing_input=3, reference_sha256=PINS,
                  r_driver_sha256=sha(driver), absolute_tolerance=2e-14)
    (dest/"checks.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf8")
    print(f"PASS {len(report)} numerical cases, {len(rejected)} invalid controls and missing input")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--download", action="store_true", help="Fetch missing upstream controls and verify SHA-256")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", type=Path, required=True)
    evaluate(parser.parse_args())
