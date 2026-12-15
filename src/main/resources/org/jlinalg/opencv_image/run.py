"""Typed transport to installed OpenCV routines for small numeric grids and static images."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys


class Unavailable(Exception):
    pass


def require(data, name):
    if not data.get(name):
        raise ValueError("Supply --" + name)
    return data[name]


def integer(data, name, lo, hi):
    value = int(require(data, name))
    if not lo <= value <= hi:
        raise ValueError(f"--{name} must be in [{lo},{hi}]")
    return value


def finite(value, name):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError("Expected finite " + name)
    return result


def choices(name, value, mapping):
    if value not in mapping:
        raise ValueError(f"Choose {', '.join(mapping)} for --{name}")
    return mapping[value]


def write_table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        if header is not None:
            w.writerow(header)
        w.writerows(rows)


def resize(data, out, cv2, np):
    with Path(data["input"]).open(encoding="utf-8-sig", newline="") as f:
        values = [[float(value) for value in row] for row in csv.reader(f, delimiter="\t")]
    if not values or not values[0] or any(len(row) != len(values[0]) for row in values):
        raise ValueError("Supply a rectangular numeric TSV without headers or empty rows")
    matrix = np.asarray(values, dtype=np.float64)
    if np.isinf(matrix).any():
        raise ValueError("Infinite input matrix value. Use NaN for explicitly missing signal")
    missing_input = int(np.isnan(matrix).sum())
    rows = integer(data, "rows", 1, 2147483647)
    cols = integer(data, "cols", 1, 2147483647)
    interpolation = data.get("interpolation", "linear")
    method = choices("interpolation", interpolation, dict(nearest=cv2.INTER_NEAREST, linear=cv2.INTER_LINEAR,
                     area=cv2.INTER_AREA, cubic=cv2.INTER_CUBIC, lanczos4=cv2.INTER_LANCZOS4))
    result = cv2.resize(matrix, (cols, rows), interpolation=method)
    missing_output = int(np.isnan(result).sum())
    if np.isinf(result).any() or (missing_output and not missing_input):
        raise ValueError("Resized values exceed float64 range")
    write_table(out / "matrix.tsv", None, result)
    return ["matrix.tsv"], dict(input_shape=list(matrix.shape), output_shape=list(result.shape), interpolation=interpolation,
                                missing_input=missing_input, missing_output=missing_output)


def points_table(path, cols, np):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if reader.fieldnames != ["id", *cols]:
            raise ValueError(f"Expected ordered TSV header id,{','.join(cols)}")
        ids, values, seen = [], [], set()
        for row in reader:
            ident = row["id"]
            if None in row or not ident or ident in seen:
                raise ValueError("Expected one nonempty unique ID and the declared number of fields per row")
            seen.add(ident)
            ids.append(ident)
            values.append([finite(row[k], k) for k in cols])
    arr = np.asarray(values, dtype=np.float32)
    if not ids or not np.isfinite(arr).all():
        raise ValueError("Supply nonempty coordinates representable as finite float32")
    return ids, arr


def tps(data, out, cv2, np):
    if not hasattr(cv2, "createThinPlateSplineShapeTransformer"):
        raise Unavailable("Install opencv-contrib-python or opencv-contrib-python-headless in the selected Python environment for TPS")
    ids, query = points_table(data["input"], ["x", "y"], np)
    _, pairs = points_table(data["landmarks"], ["source_x", "source_y", "target_x", "target_y"], np)
    source, target = pairs[:, :2].copy(), pairs[:, 2:].copy()
    if len(source) < 3 or len(np.unique(source, axis=0)) != len(source) or np.linalg.matrix_rank(
            source.astype(np.float64)-source.astype(np.float64).mean(axis=0)) != 2:
        raise ValueError("Supply at least three distinct noncollinear source landmarks")
    regularization = finite(data.get("regularization", 0), "regularization")
    if regularization < 0:
        raise ValueError("--regularization must be nonnegative")
    transformer = cv2.createThinPlateSplineShapeTransformer(regularization)
    matches = [cv2.DMatch(i, i, 0.0) for i in range(len(source))]
    transformer.estimateTransformation(source[None], target[None], matches)
    _, transformed = transformer.applyTransformation(query[None])
    moved = transformed.reshape(-1, 2)
    if moved.shape != query.shape or not np.isfinite(moved).all():
        raise ValueError("OpenCV returned invalid transformed coordinates")
    write_table(out / "points.tsv", ["id","x","y"], ((i,float(x),float(y)) for i,(x,y) in zip(ids,moved)))
    return ["points.tsv"], dict(landmarks=len(source), points=len(ids), regularization=regularization,
                               transform="source_landmarks_to_target_landmarks")


def image(path, cv2, np):
    frame = cv2.imread(str(path), cv2.IMREAD_UNCHANGED)
    if frame is None:
        raise ValueError("Could not decode the supplied image")
    if frame.dtype != np.uint8:
        raise ValueError("Supply explicitly calibrated 8-bit grayscale, BGR or BGRA images")
    if frame.ndim == 2:
        return frame
    if frame.ndim != 3 or frame.shape[2] not in (3,4):
        raise ValueError("Expected one, three or four image channels")
    gray = cv2.imread(str(path), cv2.IMREAD_GRAYSCALE)
    if gray is None:
        raise ValueError("OpenCV could not decode the grayscale image")
    return gray


def save_image(path, value, cv2):
    if not cv2.imwrite(str(path), value):
        raise ValueError("Failed to write " + path.name)


def thresholds(data, key):
    vals = [int(x) for x in require(data, key).split(",")]
    if len(vals) != 3 or not 0 <= vals[0] < vals[1] < vals[2] <= 255:
        raise ValueError("--" + key + " requires three increasing integers in [0,255]")
    return vals


def component_stats(mask, connectivity, cv2):
    return cv2.connectedComponentsWithStats(mask, connectivity=connectivity, ltype=cv2.CV_32S)


def contour_mask(frame, levels, lo, hi, cv2, np):
    combined = np.zeros_like(frame)
    for threshold, positive_value in zip(levels, levels[1:]):
        _, binary = cv2.threshold(frame, threshold, positive_value, cv2.THRESH_BINARY)
        contours, _ = cv2.findContours(binary, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
        accepted = [shape for shape in contours if lo < cv2.contourArea(shape) < hi]
        for shape in accepted:
            cv2.drawContours(combined, [shape], 0, 255, cv2.FILLED)
    return combined


def component_selection(frame, levels, lo, hi, connectivity, cv2, np):
    _, first = cv2.threshold(frame, levels[0], 255, cv2.THRESH_BINARY)
    count, labels, stats, positions = component_stats(first, connectivity, cv2)
    keep = (stats[:,cv2.CC_STAT_AREA] >= lo) & (stats[:,cv2.CC_STAT_AREA] < hi)
    keep[0] = False
    combined = np.uint8(keep[labels]) * 255
    selected = [(int(stats[j,cv2.CC_STAT_AREA]), *positions[j]) for j in range(1,count) if keep[j]]
    # Oversized first-pass components each supply a separate region for the higher threshold.
    for j in range(1,count):
        x, y, w, h, area = (int(v) for v in stats[j])
        if area < hi:
            continue
        crop = frame[y:y+h, x:x+w]
        region = labels[y:y+h, x:x+w] == j
        second = np.uint8(region & (crop > levels[1])) * 255
        n, sub, sizes, centers = component_stats(second, connectivity, cv2)
        admit = (sizes[:,cv2.CC_STAT_AREA] >= lo) & (sizes[:,cv2.CC_STAT_AREA] < hi)
        admit[0] = False
        combined[y:y+h, x:x+w] |= np.uint8(admit[sub]) * 255
        for k in range(1,n):
            if admit[k]:
                selected.append((int(sizes[k,cv2.CC_STAT_AREA]), x+centers[k,0], y+centers[k,1]))
    return combined, selected


def two_channels(data, out, cv2, np, warnings):
    op = data["operation"]
    a, b = image(data["input"], cv2, np), image(require(data,"second"), cv2, np)
    if a.shape != b.shape:
        raise ValueError("Register both images on the same pixel grid before comparison")
    first = thresholds(data, "thresholds")
    second = thresholds(data, "thresholds-b") if "thresholds-b" in data else first
    lo = finite(require(data,"min-area"), "min-area")
    hi = finite(require(data,"max-area"), "max-area")
    if lo < 0 or hi < lo:
        raise ValueError("Require 0 <= min-area <= max-area")
    conn = int(data.get("connectivity", "8"))
    if conn not in (4,8):
        raise ValueError("--connectivity must be 4 or 8")
    channel_inputs = [(a,first), (b,second)]
    selections = []
    if op == "overlap-original":
        masks = [contour_mask(frame, levels, lo, hi, cv2, np) for frame, levels in channel_inputs]
    else:
        selections = [component_selection(frame, levels, lo, hi, conn, cv2, np) for frame, levels in channel_inputs]
        masks = [pair[0] for pair in selections]
    output = ["a-mask.png","b-mask.png"]
    for name, mask in zip(output, masks):
        save_image(out / name, mask, cv2)
    info = dict(shape=list(a.shape), thresholds_a=first, thresholds_b=second, min_area=lo, max_area=hi)
    if op == "overlap-original":
        a_count, b_count = [cv2.countNonZero(m) for m in masks]
        common = cv2.bitwise_and(*masks)
        area = cv2.countNonZero(common)
        union = cv2.countNonZero(cv2.bitwise_or(*masks))
        save_image(out / "intersection.png", common, cv2)
        write_table(out / "overlap.tsv", ["a_pixels","b_pixels","intersection_pixels","union_pixels",
                    "fraction_of_a","fraction_of_b","intersection_over_union"], [[a_count,b_count,area,union,
                    area/a_count if a_count else "NA",area/b_count if b_count else "NA",area/union if union else "NA"]])
        if not a_count or not b_count:
            warnings.append("An empty channel has undefined within-channel overlap fraction (NA).")
        output.extend(["intersection.png","overlap.tsv"])
        info["area_units"] = "OpenCV geometric contour area in square pixels"
    else:
        centroids = []
        for channel, (_, selected) in zip(("A","B"), selections):
            for j, (pixels, x, y) in enumerate(selected, 1):
                centroids.append([channel,j,pixels,float(x),float(y)])
        write_table(out / "centroids.tsv", ["channel","label","pixels","x","y"],centroids)
        if not centroids:
            warnings.append("No eligible component centroids were found.")
        output.append("centroids.tsv")
        info.update(area_units="connected pixel count", connectivity=conn,
                    centroid_definition="zero-based x,y of accepted low-threshold regions and subdivided high-area regions")
    return output, info


def opening(data, out, cv2, np):
    frame = image(data["input"], cv2, np)
    threshold = integer(data, "threshold", 0, 255)
    blur = integer(data, "blur-size", 1, 255)
    size = integer(data, "opening-size", 1, 255)
    if blur % 2 != 1 or size % 2 != 1:
        raise ValueError("Use odd blur-size and opening-size values")
    method = require(data, "smoothing")
    if method == "gaussian":
        smooth = cv2.GaussianBlur(frame, (blur,blur), 0)
    elif method == "box":
        smooth = cv2.blur(frame, (blur,blur))
    else:
        raise ValueError("Choose gaussian or box for --smoothing")
    shape = require(data, "kernel")
    kernel = cv2.getStructuringElement(choices("kernel", shape, dict(ellipse=cv2.MORPH_ELLIPSE,
                                        rect=cv2.MORPH_RECT, cross=cv2.MORPH_CROSS)), (size,size))
    _, binary = cv2.threshold(smooth, threshold, 255, cv2.THRESH_BINARY)
    mask = cv2.morphologyEx(binary, cv2.MORPH_OPEN, kernel)
    save_image(out/"opened.png", mask, cv2)
    return ["opened.png"], dict(shape=list(frame.shape), smoothing=method, blur_size=blur, threshold=threshold,
                                kernel=shape, opening_size=size, foreground_pixels=cv2.countNonZero(mask))


def main():
    request = json.loads(Path(sys.argv[1]).read_text(encoding="utf8"))
    try:
        import cv2
        import numpy as np
    except (ImportError, OSError) as err:
        raise Unavailable("Install OpenCV and NumPy in the selected Python environment. " + str(err)) from err
    expected = request.get("expected-version", cv2.__version__)
    if expected != cv2.__version__:
        raise Unavailable(f"Expected cv2 {expected}, found {cv2.__version__}. Select the matching Python environment.")
    out = Path(request["out"])
    mode = request["operation"]
    warnings = []
    if mode == "resize-original":
        names, params = resize(request,out,cv2,np)
        if params["missing_input"]:
            warnings.append(f"Input contained {params['missing_input']} NaN values. OpenCV returned {params['missing_output']} NaN values; inspect matrix.tsv for missing signal.")
    elif mode == "tps-original":
        names, params = tps(request,out,cv2,np)
    elif mode == "opening-original":
        names, params = opening(request,out,cv2,np)
    elif mode in ("overlap-original","centroids-original"):
        names, params = two_channels(request,out,cv2,np,warnings)
    else:
        raise ValueError("Unsupported operation " + mode)
    hashes = {name:hashlib.sha256((out/name).read_bytes()).hexdigest() for name in names}
    receipt = dict(operation=mode, opencv_version=cv2.__version__, numpy_version=np.__version__,
                   parameters=params, output_sha256=hashes, warnings=warnings)
    (out/"runtime.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as exc:
        print(str(exc), file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        sys.exit(2)
