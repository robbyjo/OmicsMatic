"""Recalculate static human LDL class-average masks and ellipses from the P028 author release."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import urllib.request
import zipfile

import numpy as np
import scipy
from scipy import ndimage
import skimage
from skimage import filters, measure


BASE = ("https://raw.githubusercontent.com/ZTBioPhysics/The_Structure_of_ApoB100_From_Human_Low-Density_Lipoprotein/"
        "9435e2dcb59e342ca4cc5c2e1d0c59e0645b9391/")
ARCHIVE_SHA = "0576676b521728942f70bc16bd8f69fdf14fab9344505b3a6979e8c87692af1e"
STACK_SHA = "0f5a32a94b92cc57c7a7d91a7f0ebc688ad31d7ac0d4cf3146758e6291cc04a0"
SCALE = 1.916015625


def check(condition, message):
    if not condition:
        raise ValueError(message)


def source(stack, out):
    if stack is None:
        file = out / "LDL_200Classes.mrc.zip"
        with urllib.request.urlopen(BASE + "data/LDL_200Classes.mrc.zip", timeout=120) as response:
            file.write_bytes(response.read())
        check(hashlib.sha256(file.read_bytes()).hexdigest() == ARCHIVE_SHA, "Unexpected source archive")
        stack = out / "LDL_200Classes.mrc"
        with zipfile.ZipFile(file) as archive:
            stack.write_bytes(archive.read("LDL_200Classes.mrc"))
    check(hashlib.sha256(stack.read_bytes()).hexdigest() == STACK_SHA, "Unexpected LDL stack bytes")
    with stack.open("rb") as stream:
        hdr = stream.read(1024)
    check(struct.unpack_from("<4i", hdr) == (256, 256, 184, 2), "Unexpected dimensions or mode")
    return stack, np.memmap(stack, dtype="<f4", mode="r", offset=1024, shape=(184, 256, 256))


def independent(image, section):
    # MATLAB's floating grayscale histogram is defined on [0,1], with nearest integer centers.
    index = np.floor(np.clip(image.astype(np.float64), 0, 1) * 255 + .5).astype(np.uint8)
    bins = np.bincount(index.ravel(), minlength=256)
    # scikit-image returns the first optimal Otsu bin. MATLAB averages the indices of tied optima.
    # Calculate the full plateau using the equivalent within-class variance criterion.
    low_n = bins.cumsum()[:-1]
    high_n = bins.sum() - low_n
    total_sum = np.dot(np.arange(256), bins)
    low_sum = np.cumsum(np.arange(256) * bins)[:-1]
    valid = (low_n > 0) & (high_n > 0)
    score = np.full(255, -np.inf)
    score[valid] = low_sum[valid]**2 / low_n[valid] + (total_sum - low_sum[valid])**2 / high_n[valid]
    optima = np.flatnonzero(score == score.max())
    otsu = filters.threshold_otsu(hist=(bins, np.arange(256)))
    check(otsu == optima[0], f"Independent Otsu threshold disagreement in section {section}")
    threshold = optima.mean() / 255
    # Use eight-connected labeling in MATLAB's column-first discovery order.
    mask = image.astype(np.float64) > threshold
    labels, n = ndimage.label(mask.T, structure=np.ones((3,3), dtype=bool))
    counts = np.bincount(labels.ravel())[1:]
    check(n > 0, f"No component in measured section {section}")
    selected = labels.T == (1 + counts.argmax())
    prop = measure.regionprops(selected.astype(np.uint8))[0]
    # scikit-image uses point-pixel moments. Unit-square integration adds 1/12 to each axial variance.
    major = np.sqrt(prop.axis_major_length ** 2 + 4/3)
    minor = np.sqrt(prop.axis_minor_length ** 2 + 4/3)
    angle = (np.degrees(prop.orientation) % 180) - 90
    cy, cx = prop.centroid
    measured = dict(section=section, threshold=threshold, foreground_pixels=int(mask.sum()), components=n,
                    area_pixels=int(prop.area), centroid_x=cx+1, centroid_y=cy+1, orientation_degrees=angle,
                    major_pixels=major, minor_pixels=minor, major_angstrom=major*SCALE, minor_angstrom=minor*SCALE,
                    average_diameter_angstrom=(major+minor)*SCALE/2, eccentricity=np.sqrt(1-(minor/major)**2),
                    out_of_range_pixels=int(np.count_nonzero((image<0)|(image>1))))
    return measured, selected, len(optima)


def check_figure(path, out, rows):
    import pymupdf
    expected_pdf = "8ba4b4b8cd1537eca4efe3ec88012bbf373bb60e63c66b84780e03f1fd810b18"
    check(hashlib.sha256(path.read_bytes()).hexdigest() == expected_pdf, "Unexpected P028 article PDF")
    recorded = []
    with pymupdf.open(path) as doc:
        page = doc[1]
        axes = page.get_drawings()[-1]["items"]
        for xref, name, edges, axis, tick_values in [
            (54, "average_diameter_angstrom", np.arange(160, 226, 5.), 0, [160, 180, 200, 220]),
            (66, "eccentricity", .2 + .05*np.arange(13), 11, [.2, .4, .6, .8]),
        ]:
            frame = axes[axis][1]
            y_zero = frame.y1
            units_per_count = (y_zero - axes[axis+1][1].y) / 30
            x_ticks = [entry[1].x for entry in axes[axis+7:axis+11]]
            x_slope, x_intercept = np.polyfit(x_ticks, tick_values, 1)
            image = next(obj for obj in page.get_image_info(xrefs=True) if obj["xref"] == xref)
            left, top, right, bottom = image["bbox"]
            pix = pymupdf.Pixmap(doc, xref)
            rgb = np.frombuffer(pix.samples, dtype="u1").reshape(pix.height, pix.width, pix.n)
            borders = np.linspace(0, pix.width, len(edges))
            observed = np.histogram([r[name] for r in rows], edges)[0]
            for j, count in enumerate(observed):
                center = int((borders[j] + borders[j+1]) / 2)
                center_pdf = left + (center + .5) * (right - left) / pix.width
                center_units = x_slope * center_pdf + x_intercept
                check(abs(center_units - (edges[j] + edges[j+1])/2) < .1*(edges[j+1] - edges[j]),
                      f"Misaligned numerical bin at {name} {j}")
                heights = []
                for col in (center-2, center, center+2):
                    dark = np.flatnonzero(rgb[:, col].min(axis=1) < 175)
                    check(dark.size > 0, "No plotted bar at expected center")
                    upper_pdf = top + dark[0] * (bottom - top) / pix.height
                    heights.append((y_zero - upper_pdf) / units_per_count)
                check(all(round(h) == count for h in heights), f"Published bar differs at {name} bin {j+1}")
                recorded.append(dict(metric=name, low=round(edges[j],8), high=round(edges[j+1],8),
                                     digitized_count=round(heights[1]), measured_count=int(count),
                                     height_in_counts=round(heights[1],6)))
    with (out / "figure1c-histograms.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(recorded[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(recorded)
    return dict(bins_matching=len(recorded), total_by_histogram={k:sum(r["digitized_count"] for r in recorded
                if r["metric"] == k) for k in ("average_diameter_angstrom", "eccentricity")},
                maximum_height_residual_in_counts=max(abs(r["height_in_counts"] - r["digitized_count"]) for r in recorded))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path, help="New directory for independent tables and package results")
    parser.add_argument("--input", type=Path, help="Optional previously extracted, pinned LDL_200Classes.mrc")
    parser.add_argument("--jar", type=Path, help="Run the packaged CLI and compare all measurement fields and mask pixels")
    parser.add_argument("--paper-pdf", type=Path, help="Check all 25 Figure 1c histogram bins from the pinned PDF")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    file, stack = source(args.input, args.out)
    packaged = args.out / "packaged"
    actual = None
    if args.jar:
        subprocess.run(["java", "-jar", str(args.jar), "matlab-morphology", "measure", "--input", str(file),
                        "--masks", "true", "--out", str(packaged), "--no-config", "--no-log"], check=True)
        with (packaged / "measurements.tsv").open() as handle:
            actual = list(csv.DictReader(handle, delimiter="\t"))
        check(len(actual) == len(stack), "Packaged section count differs")
    rows, ties, errors = [], [], {}
    for i, raw in enumerate(stack, 1):
        row, mask, n_ties = independent(raw.T, i)
        rows.append(row)
        ties.append(n_ties)
        if actual is None:
            continue
        found = actual[i-1]
        check(found["status"] == "OK", f"Missing section result {i}")
        for key, value in row.items():
            diff = abs(float(found[key])-value)
            if key == "orientation_degrees":
                diff = min(diff % 180, 180 - diff % 180)
            check(diff < 1e-8, f"Section {i}, {key}: difference {diff}")
            errors[key] = max(errors.get(key, 0), float(diff))
        pgm = (packaged / "masks" / f"section-{i:05}.pgm").read_bytes()
        expected = f"P5\n{mask.shape[1]} {mask.shape[0]}\n255\n".encode() + (mask*255).astype("u1").tobytes()
        check(pgm == expected, f"Mask mismatch in section {i}")
    with (args.out / "independent.tsv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    summary = dict(stack_sha256=STACK_SHA, sections=len(rows), shape=list(stack.shape),
                   used_numpy=np.__version__, used_scipy=scipy.__version__, used_scikit_image=skimage.__version__,
                   otsu_max_tied_bins=max(ties), outside_histogram_range=sum(r["out_of_range_pixels"] for r in rows),
                   mean={k:float(np.mean([r[k] for r in rows])) for k in
                         ("major_angstrom","minor_angstrom","average_diameter_angstrom","eccentricity")},
                   range={k:[float(np.min([r[k] for r in rows])),float(np.max([r[k] for r in rows]))] for k in
                          ("major_angstrom","minor_angstrom","average_diameter_angstrom","eccentricity")})
    if args.paper_pdf:
        summary["published_figure_1c"] = check_figure(args.paper_pdf, args.out, rows)
    if actual is not None:
        summary.update(jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(), measured_mask_pixels=int(stack.size),
                       maximum_absolute_differences=errors)
    (args.out / "comparison.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf8")


if __name__ == "__main__":
    main()
