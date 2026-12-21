# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks for the pinned GC/FID demonstration files."""
import csv
import math
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

try:
    import numpy as np
    from rainbow.agilent.chemstation import parse_ch
except ImportError as exc:
    raise SystemExit(f"SKIP3. Install rainbow-api 1.10.0, NumPy 2 and lxml before comparing. {exc}") from exc


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src, delimiter="\t"))


def vendor(folder):
    xml = folder / "Result.xml"
    if xml.exists():
        root = ET.parse(xml)
        channel, = [s for s in root.find("Chromatograms") if s.findtext("Detector") == "FID1"]
        fields = ("RetTime", "Area", "AreaPercent", "Height", "Width", "TimeStart", "TimeEnd",
                  "BaselineStart", "BaselineEnd", "AreaSum")
        return [[float(p.findtext(f)) for f in fields] for p in channel.findall("IntegrationResults")]
    report = (folder / "Report.TXT").read_text(encoding="utf-16")
    section = report.split("Signal 1: FID1 A,", 1)[1]
    header, total = section.split("Totals :", 1)
    result = []
    for line in header.splitlines():
        f = line.split()
        if f and f[0].isdigit():
            width, area, height, pct = map(float, f[-4:])
            result.append([float(f[1]), area, pct, height, width, *([None]*4), float(total.split()[0])])
    return result


def integrate(x, y, row):
    lo, hi, left, right = row[5:9]
    points = np.r_[lo, x[(x > lo) & (x < hi)], hi]
    net = np.interp(points, x, y) - np.interp(points, [lo, hi], [left, right])
    return float(np.trapezoid(net, x=points) * 60)


def check(folder: Path, output: Path, windows: Path):
    ch = folder / "FID1A.ch"
    payload = ch.read_bytes()
    version = int(payload[1:4])
    ref = parse_ch(str(ch))
    x, y = ref.xlabels, ref.data[:, 0]
    extra = len(y) - len(x)
    require(ref.detector == "FID", "Expected FID")
    # Preserve evidence of rainbow's additional untimed value for these version-181 records.
    require(extra == int(version == 181), "Unexpected rainbow timestamp count")
    if extra:
        require(payload[-2:] == b"\x00\x00" and y[-1] == y[-2], "Unexpected trailing sample")
    first, last = struct.unpack_from(">ff", payload, 0x11a)
    actual = np.loadtxt(output / "trace.tsv", delimiter="\t", skiprows=1)
    require(actual.shape == (len(x), 2), f"Point count differs for {folder.name}")
    require(np.array_equal(actual[:, 1], y[:len(x)]), "Intensity mismatch")
    require(np.allclose(actual[:, 0], x, atol=1e-12, rtol=0), "Time mismatch")
    reference = vendor(folder)
    peaks = read(output / "peaks.tsv")
    require(len(reference) == len(peaks) > 0, f"Missing peaks for {folder.name}")
    fields = ("RT_MIN", "AREA", "AREA_PERCENT", "HEIGHT_PA", "WIDTH_MIN", "START_MIN",
              "END_MIN", "BASE_START_PA", "BASE_END_PA", "AREA_SUM")
    selected, isolated, shared, alternative = [], [], [], []
    for i, (p, expected) in enumerate(zip(peaks, reference), 1):
        require(p["SAMPLE"] == folder.stem and int(p["PEAK"]) == i, "Peak key mismatch")
        for column, v in zip(fields, expected):
            ok = p[column] == "NA" if v is None else float(p[column]) == v
            require(ok, f"{folder.name} peak {i} field {column}")
        lo, hi = expected[5:7]
        if lo is None:
            require(all(p[k] == "NA" for k in ("CHECK_AREA", "CHECK_RELATIVE_ERROR", "OVERLAP")),
                    "Cannot integrate an area report without boundaries")
            continue
        overlap = sum(q[5] < hi and q[6] > lo for q in reference) > 1
        require(p["OVERLAP"] == str(overlap).upper(), "Wrong overlap flag")
        measured = integrate(x, y[:len(x)], expected)
        delta = (measured - expected[1])/expected[1]
        require(math.isclose(measured, float(p["CHECK_AREA"]), rel_tol=1e-8, abs_tol=1e-7)
                and math.isclose(delta, float(p["CHECK_RELATIVE_ERROR"]), rel_tol=1e-8, abs_tol=1e-8),
                "Trapezoid calculation differs")
        if overlap:
            shared.append(abs(delta))
        else:
            isolated.append(abs(delta))
            selected.append([i, *expected[5:9]])
            if extra:
                expanded = np.linspace(first/60000, last/60000, len(y))
                alternative.append(abs(integrate(expanded, y, expected)/expected[1]-1))
    if selected:
        with windows.open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["PEAK", "START_MIN", "END_MIN", "BASE_START_PA", "BASE_END_PA"])
            writer.writerows(selected)
    require(max(isolated, default=0) < 0.0001, f"Unexpected isolated area error for {folder.name}")
    return dict(encoding=version, points=len(x), untimed_values=extra, peaks=len(peaks),
                area_sum=reference[0][-1], listed_area=math.fsum(q[1] for q in reference),
                percent=math.fsum(q[2] for q in reference), isolated=len(isolated), overlap=len(shared),
                max_relative_error=max(isolated, default=None), max_overlap_error=max(shared, default=None),
                max_error_including_terminator=max(alternative, default=None))
