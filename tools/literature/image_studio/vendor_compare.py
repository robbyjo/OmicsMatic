"""Compare the Image Studio CLI to a saved LI-COR acquisition and two published Western Bands tables."""
import argparse
import csv
import hashlib
import json
import math
import struct
import subprocess
import zipfile
from decimal import Decimal, localcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
TUTORIAL_SHA = "6e80581c66449c9d604341fe2e9de009a9c1cd9b03944dde1295610ab2e2eee0"
TABLE_SHA = "80f37958294d84f7e3e8485995a727486ff6d6286a088c9e2f63348eba17194d"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def results(directory):
    with (directory / "bands.tsv").open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def raw_shapes(acquisition):
    headers, oracle, bounds, area = [], {}, {}, {}
    with (acquisition / "0010000_01_shape.txt").open(encoding="ascii", newline="") as stream:
        for row in csv.reader(stream, delimiter="\t"):
            if row[0] == "Tag Type":
                headers = row
            elif row[0] == "Shape Definition":
                r = dict(zip(headers, row))
                area[r["Id"]] = int(r["Pixel Area"])
            elif row[0] == "Shape Boundary":
                points = list(zip(map(int, row[4::2]), map(int, row[5::2])))
                (x, y), (right, _), (_, bottom), _, _ = points
                bounds[row[1]] = [x, y, right - x, bottom - y]
            elif row[0] == "Shape Quantification":
                oracle[row[1]] = dict(zip(headers, row))
    assert len(bounds) == 7 and bounds.keys() == oracle.keys() == area.keys()
    return bounds, area, oracle


def half_ulp32(value):
    binary = struct.unpack("<I", struct.pack("<f", abs(value)))[0]
    rounded = struct.unpack("<f", struct.pack("<I", binary))[0]
    return (struct.unpack("<f", struct.pack("<I", binary + 1))[0] - rounded) / 2


def shape_checks(output, area, oracle):
    keys = {"area": "Pixel Area", "total": "Total Raw Intensity", "min": "Min Intensity",
            "max": "Max Intensity", "mean": "Mean", "background": "Background", "signal": "Signal"}
    matched = exact = 0
    rows = results(output)
    if len(rows) != 7 or {row["band"] for row in rows} != set(oracle):
        raise ValueError("Expected all seven manufacturer shape IDs")
    for row in rows:
        key = row["band"]
        r = oracle[key]
        for name, vendor in keys.items():
            actual = float(row[name])
            expected = area[key] if name == "area" else float(r[vendor])
            budget = 0 if name in ("area", "min", "max") else half_ulp32(expected)
            if name == "signal":
                bg = float(r["Background"])
                budget += half_ulp32(float(r["Total Raw Intensity"])) + area[key] * half_ulp32(bg) + half_ulp32(area[key] * bg)
            if not math.isfinite(actual) or abs(actual - expected) > budget:
                raise ValueError(f"{key} {name}: {actual} differs from saved {expected}, bound {budget}")
            matched += 1
            exact += actual == expected
    return dict(archived_fields=matched, exactly_equal_fields=exact)


def interval(text):
    value = Decimal(text)
    half = Decimal(5).scaleb(value.as_tuple().exponent - 1)
    return value - half, value + half


def intersect(a, b):
    out = max(a[0], b[0]), min(a[1], b[1])
    if out[1] < out[0]:
        raise ValueError("Source table display intervals are inconsistent")
    return out


def normalized_checks(expected, observed):
    if len(expected) != len(observed):
        raise ValueError("Incomplete normalized band table")
    source = {(r["lane"], r["band"], r["channel"]): r for r in expected}
    keys = [(r["lane"], r["band"], r["channel"]) for r in observed]
    assert len(keys) == len(set(keys)) and set(keys) == set(source)
    singleton = {r["lane"]: Decimal(r["signal"]) for r in expected if r["channel"] == "700" and r["normalization_factor"] != "NaN"}
    maximum = max(singleton.values())
    # Check a single compatible unrounded maximum across all lanes. Each target and
    # its reference must also admit the very same unrounded lane factor.
    factor_ranges = {}
    maximum_range = interval(str(maximum))
    finite = undefined = 0
    for row in observed:
        r = source[row["lane"], row["band"], row["channel"]]
        f, sig = float(row["normalization_factor"]), float(row["normalized_signal"])
        if r["normalization_factor"] == "NaN":
            assert r["normalized_signal"] == "NaN" and math.isnan(f) and math.isnan(sig)
            undefined += 1
            continue
        finite += 1
        lane = r["lane"]
        factor = singleton[lane] / maximum
        assert math.isclose(f, float(factor), rel_tol=2e-14)
        assert math.isclose(sig, float(Decimal(r["signal"]) / factor), rel_tol=2e-14)
        fr = interval(r["normalization_factor"])
        if lane == "L01":
            fr = intersect(fr, (Decimal(1), Decimal(1)))
        if lane in factor_ranges:
            fr = intersect(fr, factor_ranges[lane])
        if r["channel"] == "700":
            maximum_range = intersect(maximum_range, interval(r["normalized_signal"]))
        else:
            lo, hi = interval(r["signal"])
            nl, nh = interval(r["normalized_signal"])
            fr = intersect(fr, (lo / nh, hi / nl))
        factor_ranges[lane] = fr
    for lane, (lo, hi) in factor_ranges.items():
        vl, vh = interval(str(singleton[lane]))
        maximum_range = intersect(maximum_range, (vl / hi, vh / lo))
    assert finite == 23 and undefined == 9 and len(factor_ranges) == 7
    return dict(rows=len(observed), finite_bands=finite, undefined_marker_bands=undefined,
                singleton_reference_lanes=len(singleton), rounded_display_values_compatible=2 * finite,
                undefined_display_values_matched=2 * undefined)


def main(java, jar, stage, work):
    jar, stage, work = jar.resolve(), stage.resolve(), work.resolve()
    acquisition = stage / "0010000_01"
    archive = stage / "tutorial-images.zip"
    if sha(archive) != TUTORIAL_SHA:
        raise ValueError("Tutorial archive changed")
    with zipfile.ZipFile(archive) as z:
        for name in ("0010000_01_acq.txt", "0010000_01_shape.txt", "0010000_01_Chemi.TIF"):
            if (acquisition / name).read_bytes() != z.read("0010000_01/" + name):
                raise ValueError("Extracted acquisition differs from its archive")
    source = ROOT / "docs/literature/image-studio/VENDOR-NORMALIZATION.tsv"
    if sha(source) != TABLE_SHA:
        raise ValueError("Printed reference transcription changed")
    work.mkdir(exist_ok=False)
    def call(command, *args):
        out = work / command
        with (work / (command + ".log")).open("xb") as log:
            subprocess.run([str(java), "-jar", str(jar), "image-studio", command, *map(str, args), "--out", str(out)],
                           cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)
        return out
    bounds, area, oracle = raw_shapes(acquisition)
    channel = work / "channels.tsv"
    regions = work / "regions.tsv"
    save_table(channel, ["channel", "path", "page", "encoding"], [["Chemi", acquisition / "0010000_01_Chemi.TIF", 1, "binary16"]])
    save_table(regions, ["lane", "band", "channel", "role", "x", "y", "width", "height"],
               [["shapes", k, "Chemi", "band", *coords] for k, coords in bounds.items()])
    direct = call("measure", "--channels", channel, "--regions", regions, "--background", "average",
                  "--border-sides", "top-bottom", "--border-width", "2")
    saved = call("acquisition", "--directory", acquisition)
    checked = shape_checks(direct, area, oracle)
    saved_rows, explicit_rows = results(saved), results(direct)
    if {row["image"] for row in saved_rows} != {"0010000_01"} or {row["image"] for row in explicit_rows} != {"image"}:
        raise ValueError("Unexpected image provenance")
    def measurements(rows):
        return [{key: value for key, value in row.items() if key != "image"} for row in rows]
    if shape_checks(saved, area, oracle) != checked or measurements(saved_rows) != measurements(explicit_rows):
        raise ValueError("Direct measurement and saved acquisition disagree")
    with source.open(encoding="utf-8", newline="") as stream:
        ref = list(csv.DictReader(stream, delimiter="\t"))
    vendor = work / "export.tsv"
    save_table(vendor, ["Image Name", "Lane Name", "Name", "Channel", "Signal"],
               [[r[c] for c in ("image", "lane", "band", "channel", "signal")] for r in ref])
    normal = call("normalize", "--bands", vendor, "--normalization-channel", "700")
    with localcontext() as ctx:
        ctx.prec = 50
        normalized = normalized_checks(ref, results(normal))
    return dict(status="PASS", jar_sha256=sha(jar), tutorial_archive_sha256=TUTORIAL_SHA, transcription_sha256=TABLE_SHA,
                manufacturer_shapes=7, fields=["area", "total", "min", "max", "mean", "background", "signal"],
                raw_tiff="Genuine uncompressed tiled IEEE binary16 chemiluminescence acquisition.",
                raw_measurement=checked, saved_acquisition_equal_to_explicit_measure=True, normalization=normalized,
                precision="Area and extrema must match exactly. Total, mean and background are checked within half a binary32 unit. For signal the bound propagates half-unit errors in the reported total, area times the background, product and final result. Each printed Western Bands value is bounded by its last shown decimal digit; all rows must jointly admit one reference maximum and one shared factor per eligible lane. Independent calculations also check the command with its actual rounded inputs.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "stage", "work", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    report = main(a.java, a.jar, a.stage, a.work)
    with a.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
