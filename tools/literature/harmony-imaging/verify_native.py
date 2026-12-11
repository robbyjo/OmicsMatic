"""Compare packaged fluorescence cytometry with independent SciPy measurements on public human U2OS images."""
import argparse
import csv
import hashlib
import json
import platform
import subprocess
from pathlib import Path

import imagecodecs
import numpy as np
import scipy
from scipy import ndimage as nd
import skimage
from skimage.filters import threshold_otsu
from skimage.measure import label
import tifffile


PHENIX = {
    "A01": ("0852ec5d-a8cd-4fd4-832a-90d7c5e602cc.tiff", "8f9f96a7-46c3-44f4-b283-502dd9d8b336.tiff",
            "986c1f5d494dd07759af0e7a2b0174d363f5e0032e2634b6f83daede03287a92", "6e18c5e2e6f41acbf12409767edec30e222956eaaeb4c27994fa92a4166197cb"),
    "A02": ("0be5cbae-7d1d-4836-9703-c249e3a57d22.tiff", "bd4e4729-f081-4121-9c2a-a1c840530cf4.tiff",
            "ecd0a7c235c6db00c639be0fc1fd5cd517cce40d6bf2ff0d66f9e07ffbf7268f", "1de2151cd8a89c508ee0b7c749c3b769d432cb33d93077763fb16fe4cb26657a"),
}
BBBC = "IXMtest_A02_s1_w1051DAA7C-7042-435F-99F0-1E847D9B42CB"
STRUCTURE = np.ones((3, 3), dtype=bool)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def expected(labels, image, spots, min_area, min_spots, border, background):
    ids, sizes = np.unique(labels[labels > 0], return_counts=True)
    large = ids[sizes >= min_area]
    edges = np.unique(np.concatenate((labels[0], labels[-1], labels[:, 0], labels[:, -1])))
    kept = np.setdiff1d(large, edges) if border else large
    region = np.where(np.isin(labels, kept), labels, 0)
    values = image.astype(np.float64) - background
    area = nd.sum_labels(np.ones_like(region), region, index=kept)
    sums = nd.sum_labels(values, region, index=kept)
    means = nd.mean(values, region, index=kept)
    medians = nd.median(values, region, index=kept)
    centers = nd.center_of_mass(np.ones_like(region), region, index=kept)
    geometry = dict(width=region.shape[1], height=region.shape[0], input_objects=len(ids),
                    below_min_area=len(ids) - len(large), border_excluded=len(large) - len(kept),
                    retained_objects=len(kept), retained_pixels=area.sum(),
                    pooled_pixel_mean=values[region > 0].mean() if len(kept) else None,
                    mean_of_object_means=means.mean() if len(kept) else None)
    counts = {i: None for i in kept}
    more = dict.fromkeys(("input_spots", "below_min_spot_area", "unassigned_spots", "assigned_spots",
                          "positive_objects", "positive_fraction"))
    if spots is not None:
        spot_ids, spot_sizes = np.unique(spots[spots > 0], return_counts=True)
        eligible = spot_ids[spot_sizes >= min_spots]
        lowest = nd.minimum(region, labels=spots, index=eligible)
        highest = nd.maximum(region, labels=spots, index=eligible)
        owners = lowest[(lowest == highest) & (lowest > 0)]
        counts = {i: np.count_nonzero(owners == i) for i in kept}
        positives = sum(n > 0 for n in counts.values())
        more.update(input_spots=len(spot_ids), below_min_spot_area=len(spot_ids) - len(eligible),
                    unassigned_spots=len(eligible) - len(owners), assigned_spots=len(owners),
                    positive_objects=positives, positive_fraction=positives / len(kept) if len(kept) else None)
    rows = []
    for i, pixels, total, mean, median, (y, x) in zip(kept, area, sums, means, medians, centers, strict=True):
        rows.append(dict(object_id=i, pixels=pixels, centroid_x=x, centroid_y=y, intensity_sum=total,
                         intensity_mean=mean, intensity_median=median, spots=counts[i],
                         puncta_positive=int(counts[i] > 0) if spots is not None else None))
    return region, rows, {**geometry, **more}


def compare_values(rows, wanted):
    assert len(rows) == len(wanted)
    for actual, target in zip(rows, wanted, strict=True):
        assert actual.keys() == target.keys()
        for key, value in target.items():
            if value is None:
                assert actual[key] == "NA", (key, actual[key])
            else:
                np.testing.assert_allclose(float(actual[key]), value, rtol=2e-13, atol=1e-11, err_msg=key)


def run_case(args, name, options, inputs):
    labels, image, spots, *settings = inputs
    output = args.work / name
    command = [str(args.java), "-jar", str(args.jar), "harmony-imaging", "measure", "--no-config", "--no-log"]
    for key, val in options.items():
        command += ["--" + key, str(val)]
    subprocess.run(command + ["--out", str(output)], check=True)
    result = output / "results"
    mask, wanted, summary = expected(labels, image, spots, *settings)
    rows = read_tsv(result / "objects.tsv")
    compare_values(rows, wanted)
    field = read_tsv(result / "field.tsv")
    compare_values(field, [summary])
    actual_mask = np.zeros(mask.shape, dtype=np.int32)
    for run in read_tsv(result / "regions.tsv"):
        y, x0, x1, ident = (int(run[key]) for key in ("y", "x_start", "x_end_exclusive", "object_id"))
        assert 0 <= y < mask.shape[0] and 0 <= x0 < x1 <= mask.shape[1] and ident > 0
        assert np.all(actual_mask[y, x0:x1] == 0)
        actual_mask[y, x0:x1] = ident
    np.testing.assert_array_equal(actual_mask, mask)
    public_options = {k: (v.name if isinstance(v, Path) else v) for k, v in options.items()}
    info = dict(case=name, options=public_options, field=field[0], matched_object_rows=len(rows),
                matched_object_cells=sum(len(r) for r in rows), matched_field_cells=len(field[0]),
                matched_mask_pixels=mask.size, output_sha256={p.name: sha(p) for p in sorted(result.iterdir())})
    return info, rows, mask


def vendor_rows(folder):
    path = folder / "objects_population - cells.first-three-wells.txt"
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(row for row in reader if row[:5] == ["Row", "Column", "Plane", "Timepoint", "Field"])
        values = {"A01": [], "A02": []}
        for row in reader:
            if row[0] != "1" or row[1] not in ("1", "2") or row[2:5] != ["1", "0", "3"]:
                continue
            values["A0" + row[1]].append(dict(zip(header, row, strict=True)))
    return sha(path), values


def spread(rows, key):
    a = [float(row[key]) for row in rows]
    return dict(min=min(a), median=float(np.median(a)), max=max(a))


def run(args):
    args.work.mkdir(parents=True, exist_ok=False)
    trials, comparisons = [], {}
    vendor_hash, vendor = vendor_rows(args.phenix_inputs)
    for well, (dna, alexa, d1, d2) in PHENIX.items():
        dna_path, signal_path = args.phenix_inputs / dna, args.phenix_inputs / alexa
        assert sha(dna_path) == d1 and sha(signal_path) == d2
        raw, image = tifffile.imread(dna_path), tifffile.imread(signal_path)
        nuclei = nd.label(raw > 1000, structure=STRUCTURE)[0]
        spots = nd.label(image > 2400, structure=STRUCTURE)[0]
        options = dict(image=signal_path, **{"nuclear-image": dna_path, "nuclear-threshold": 1000,
                       "spot-image": signal_path, "spot-threshold": 2400, "min-area": 80, "min-spot-area": 3})
        spec = (nuclei, image, spots, 80, 3, True, 0)
        info, rows, mask = run_case(args, "phenix-" + well, options, spec)
        trials.append(info)
        published = vendor[well]
        assert len(published) == {"A01": 392, "A02": 449}[well]
        comp = dict(field=3, row=1, column=int(well[1:]), plane=1, timepoint=0,
                    vendor_export_cells=len(published), native_threshold_objects=len(rows),
                    count_difference_native_minus_vendor=len(rows) - len(published),
                    authors_excluded_well_from_downstream_scoring=(well == "A01"))
        for native, original in (("intensity_mean", "Mean"), ("intensity_median", "Median"), ("intensity_sum", "Sum")):
            column = "Cells - Intensity_Nucleus_Alexa 488 " + original
            comp[native] = dict(native=spread(rows, native), vendor=spread(published, column), vendor_column=column)
        comparisons[well] = comp
        if well == "A02":
            # Independently generate segmented masks from these real channels and exercise the label-input path.
            region_file, spot_file = args.work / "A02-regions.tif", args.work / "A02-spots.tif"
            tifffile.imwrite(region_file, nuclei.astype(np.int32), metadata=None)
            tifffile.imwrite(spot_file, spots.astype(np.int32), metadata=None)
            opts = {"image": signal_path, "labels": region_file, "spot-labels": spot_file, "min-area": 80, "min-spot-area": 3}
            check, _, _ = run_case(args, "phenix-A02-supplied-labels", opts, spec)
            assert check["output_sha256"] == info["output_sha256"]
            trials.append(check)
    dna_path, png = args.bbbc_inputs / (BBBC + ".tif"), args.bbbc_inputs / (BBBC + ".png")
    assert sha(dna_path) == "9eacee0e5a4c29af70307af4d310320632e31ed84b4d8b5fd4fce42930f780ec"
    assert sha(png) == "c56c246edcd456f81fb0d61d318c2b7a378afba207bd0b409834db16d30cfb72"
    image = tifffile.imread(dna_path)
    manual = label(imagecodecs.png_decode(png.read_bytes())[:, :, 0], background=0, connectivity=2)
    ref = args.work / "BBBC039-nuclei.tif"
    tifffile.imwrite(ref, manual.astype(np.uint16), metadata=None)
    supplied, _, _ = run_case(args, "bbbc039-manual", {"image": dna_path, "labels": ref, "background": 50},
                              (manual, image, None, 1, 1, True, 50))
    trials.append(supplied)
    threshold = int(threshold_otsu(image))
    auto = nd.label(image > threshold, structure=STRUCTURE)[0]
    seg, _, _ = run_case(args, "bbbc039-raw", {"image": dna_path, "nuclear-image": dna_path, "nuclear-threshold": threshold},
                         (auto, image, None, 1, 1, True, 0))
    trials.append(seg)
    binary, truth = auto > 0, manual > 0
    overlap = int(np.count_nonzero(binary & truth))
    return dict(status="PASS", jar_sha256=sha(args.jar), independent_versions=dict(python=platform.python_version(),
                numpy=np.__version__, scipy=scipy.__version__, skimage=skimage.__version__, tifffile=tifffile.__version__,
                imagecodecs=imagecodecs.__version__), cases=trials, matched_object_cells=sum(t["matched_object_cells"] for t in trials),
                matched_field_cells=sum(t["matched_field_cells"] for t in trials),
                matched_mask_pixels=sum(t["matched_mask_pixels"] for t in trials),
                same_field_vendor_comparison=comparisons, vendor_export_input_sha256=vendor_hash,
                vendor_scope="Descriptive field distributions. The authors measured filtered cells after proprietary segmentation and registration. The native method thresholds cycle-1 Hoechst. The identically named Alexa 488 features need not have the same masks or preprocessing. No paired objects or vendor equivalence inferred.",
                bbbc039_foreground=dict(otsu_raw_threshold=threshold, manual_foreground_pixels=int(truth.sum()),
                  threshold_foreground_pixels=int(binary.sum()), intersection_pixels=overlap,
                  whole_field_foreground_dice=2 * overlap / int(binary.sum() + truth.sum()),
                  native_components_before_filter=int(auto.max()), annotated_objects_before_filter=int(manual.max())),
                historical_paper_image_replays=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "phenix-inputs", "bbbc-inputs", "work", "receipt"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    config = parser.parse_args()
    if config.receipt.exists():
        parser.error("Supply a new receipt path")
    evidence = run(config)
    config.receipt.write_text(json.dumps(evidence, indent=2, allow_nan=False) + "\n", encoding="utf-8")
