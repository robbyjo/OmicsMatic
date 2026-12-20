#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Estimate five population-specific Figure 4B controls from the pinned P235 PDF.

Reads the supplied PDF locally. Requires Pillow and Poppler's pdftoppm on PATH.
No installation, network access, image files or participant data are needed.
"""
import argparse
from collections import Counter
import hashlib
import io
import json
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/PMC11344006.1.pdf"
PDF_SHA256 = "2a5f95d1846329ef20684bb952855d486d568c6051688165bf93fc3d0394fec2"
PAGE = 10  # Journal page 1708
BASE_HEIGHT = 1750
SCALES = (2, 3, 4)
# Page coordinates at BASE_HEIGHT, relative to the upper left corner.
# Each row lists the start and exclusive end of its marker band and the axis baseline.
ROWS = {"AFR": (140, 274, 292), "SAS": (324, 458, 474), "AMR": (507, 640, 651),
        "EUR": (686, 808, 825), "EAS": (856, 988, 1003)}
LEFT, TOP, WIDTH, HEIGHT = 700, 120, 350, 930
KEYS = ("mean_kbp", "top5_cutoff_kbp", "largest_kbp")


class Unavailable(Exception):
    pass


def centers(counts, minimum):
    """Collapse neighboring columns of a single line using their matching pixel counts."""
    groups = []
    for x in sorted(k for k, n in counts.items() if n > minimum):
        if not groups or groups[-1][-1] + 1 != x:
            groups.append([])
        groups[-1].append(x)
    return [sum(counts[x] * (x + 0.5) for x in group) / sum(counts[x] for x in group)
            for group in groups]


def measure(pixels, name, scale):
    start, end, baseline = ROWS[name]
    # Locate the five ticks independently for each panel. Ignore the thinner horizontal axis.
    tick = Counter()
    for y in range((baseline - TOP - 5) * scale, (baseline - TOP + 5) * scale):
        for x in range(WIDTH * scale):
            if max(pixels[x, y]) < 90:
                tick[x] += 1
    ticks = centers(tick, 3 * scale)
    if len(ticks) != 5:
        raise ValueError(f"{name} requires five visible axis ticks, observed {len(ticks)}")
    span = ticks[4] - ticks[0]
    if not 290 <= span / scale <= 295 or any(
            abs(t - ticks[0] - i * span / 4) > scale for i, t in enumerate(ticks)):
        raise ValueError(f"{name} has an inconsistent 0 to 100 kbp axis")

    # Use blue and purple dashed lines and the solid green regional maximum.
    # Skip the population label on the right and the legend above the first row.
    mean, cutoff, largest = Counter(), Counter(), Counter()
    for y in range((start - TOP) * scale, (end - TOP) * scale):
        for x in range(22 * scale, 240 * scale):
            r, g, b = pixels[x, y]
            if b - r > 78 and b - g > 60:
                mean[x] += 1
            if 23 < b - r < 74 and b - g > 65 and r - g > 27:
                cutoff[x] += 1
            if g - r > 60 and g - b > 35:
                largest[x] += 1

    def page_x(x):
        return round(x + LEFT * scale, 3)

    data = dict(tick_x_px=[page_x(x) for x in ticks], marker_x_px={})
    for key, counts in zip(KEYS, (mean, cutoff, largest)):
        peaks = centers(counts, 0.16 * (end - start) * scale)
        if key == "top5_cutoff_kbp" and name == "EUR":
            # Purple lies under green. A narrow JPEG fringe is not a reliable marker.
            data[key] = data["marker_x_px"][key] = None
            continue
        if len(peaks) != 1 or not ticks[0] <= peaks[0] <= ticks[-1]:
            raise ValueError(f"{name} requires one identifiable line for {key}, observed {len(peaks)}")
        data["marker_x_px"][key] = page_x(peaks[0])
        data[key] = round(100 * (peaks[0] - ticks[0]) / span, 3)
    return data


def calibrate(pdf):
    if hashlib.sha256(pdf).hexdigest() != PDF_SHA256:
        raise ValueError("Wrong PDF bytes. Restore the pinned P235 article from P235-block-inputs.json")
    try:
        from PIL import Image, __version__ as pillow
    except ImportError as exc:
        raise Unavailable("Use Python with Pillow installed where permitted") from exc
    renderer = shutil.which("pdftoppm")
    if renderer is None:
        raise Unavailable("Provide a permitted Poppler installation with pdftoppm on PATH")
    version = subprocess.run([renderer, "-v"], capture_output=True, check=True, timeout=20)
    label = (version.stderr or version.stdout).decode(errors="replace").splitlines()
    if not label:
        raise ValueError("Could not identify the pdftoppm version")
    populations = {name: dict(by_height={}) for name in ROWS}
    for scale in SCALES:
        height = BASE_HEIGHT * scale
        # Read and render only in memory. No output prefix sends the PNG to stdout.
        cmd = [renderer, "-f", str(PAGE), "-l", str(PAGE), "-singlefile", "-scale-to", str(height),
               "-x", str(LEFT * scale), "-y", str(TOP * scale), "-W", str(WIDTH * scale),
               "-H", str(HEIGHT * scale), "-png", "-"]
        output = subprocess.run(cmd, input=pdf, capture_output=True, check=True, timeout=90)
        with Image.open(io.BytesIO(output.stdout)) as chart:
            if chart.size != (WIDTH * scale, HEIGHT * scale):
                raise ValueError("Unexpected render size. Check the Poppler build and pinned PDF")
            rgb = chart.convert("RGB")
            for name, summary in populations.items():
                summary["by_height"][str(height)] = measure(rgb.load(), name, scale)
    for name, summary in populations.items():
        for key in KEYS:
            values = [row[key] for row in summary["by_height"].values()]
            if name == "EUR" and key == "top5_cutoff_kbp":
                summary[key] = None
                summary["cutoff_status"] = "obscured"
            else:
                if max(values) - min(values) > 0.5:
                    raise ValueError(f"Unstable marker calibration for {name} {key}. Review Figure 4B")
                summary[key] = round(statistics.median(values), 1)
    return dict(status="PASS", source=SOURCE, page=PAGE, panel="4B", pdf_sha256=PDF_SHA256,
                runtime=dict(pdftoppm=label[0], pillow=pillow, python=sys.version.split()[0]),
                method="Median across three page heights. Calibrate each panel on its own 0 and 100 kbp ticks. "
                       "Pixel positions refer to the entire page. Retain the obscured EUR cutoff as null.",
                scope="Approximate visual controls only. Rendering agreement is not a confidence interval. "
                      "Do not infer block endpoints, tie handling, simulation P values or exact ranks. "
                      "The figure omits lengths above 100 kbp only from view. Keep them in distributions.",
                populations=populations)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if args.report.exists() or args.report.is_symlink():
        raise ValueError("Supply a new report path without overwriting any prior analysis")
    result = calibrate(args.pdf.read_bytes())
    report = json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        f.write(report)
    print("PASS. Five approximate Figure 4B controls. The EUR threshold is obscured and remains null.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print(f"SKIP3. {exc}. Retry with a new report path.", file=sys.stderr)
        sys.exit(3)
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore the article, check read and output permissions and provide pdftoppm on PATH.",
              file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        print(f"FAIL2. {exc}. Check the exact article and renderer. Retry with a fresh report path.",
              file=sys.stderr)
        sys.exit(2)
