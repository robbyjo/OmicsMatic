"""Compare the Figure 7c panel rasters with all eight deposited Stereo-seq sections.

extract requires pypdf, Pillow and NumPy. compare requires requests, h5py, OpenCV
and NumPy. The two stages may use separate Python environments.
"""
import argparse
import hashlib
import io
import json
from collections import OrderedDict
from contextlib import closing
from pathlib import Path
from urllib.request import urlopen

import numpy as np

ARTICLE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649600.1/PMC13649600.1.pdf"
ARTICLE_SHA = "dbd03d2e22051097ca4765b1a39a71a6df86e6cd5bc74139faa647b1abe38a30"
SECTIONS = ("A02993E1", "A02989E1", "A02994D6", "A02994E6", "C01939A4", "C01939A5",
            "C01939A6", "C01939B2")
PORTAL = ("https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/"
          "2026_Erickson_Gerstein_Galimullina/StereoSeq/")
PALETTE_SOURCE = ("https://github.com/TBouderlique/human_face_development/blob/"
                  "ea1a5fcc81495d889c3d4252f62d658ce53df0b2/spatial/stereoseq/"
                  "05_cmt_sig_overlaid_on_cts/plt_commot_signals_overlaid_on_celltypes.py#L287-L346")
# RGB values for the CSS/Matplotlib named colors used by the study authors.
PALETTE = {"neruons": (255, 0, 0), "osteogenic": (165, 42, 42),
           "chondrocytes": (0, 0, 255), "neural progenitors": (0, 128, 0),
           "interneurons": (128, 0, 128), "mesenchyme": (255, 165, 0)}
PANELS = {"NRG": ("/Im2", (561, 521)), "PTN": ("/Im3", (551, 522))}
THRESHOLDS = (200, 220, 235, 245)
PANEL_ARRAYS_SHA = "a02538fdf45adad57ba4ab27a105c659ed6fc0989ab32221046b0a96a7c36fb2"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def extract(args):
    from PIL import Image
    from pypdf import PdfReader

    if args.pdf:
        pdf = args.pdf.read_bytes()
    else:
        with urlopen(ARTICLE, timeout=120) as stream:
            pdf = stream.read()
    if digest(pdf) != ARTICLE_SHA:
        raise ValueError("Source PDF SHA-256 differs from the published file")
    page = PdfReader(io.BytesIO(pdf)).pages[11]
    arrays = {}
    for panel, (resource, shape) in PANELS.items():
        raster = page.images[resource].image.convert("RGB")
        if raster.size != shape:
            raise ValueError("Unexpected source raster size for " + panel)
        rgb = np.asarray(raster).astype("int32")
        def thumbnail(gray):
            return np.asarray(Image.fromarray(gray).resize((160, 160), Image.Resampling.BOX))
        arrays[panel + "_minimum"] = thumbnail(rgb.min(axis=2).astype("uint8"))
        # Reject gray, black arrows and shades far from every published color.
        distances = np.array([np.sum((rgb - color) ** 2, axis=2) for color in PALETTE.values()])
        nearest = distances.argmin(axis=0)
        colored = distances.min(axis=0) <= 64 ** 2
        for i, label in enumerate(PALETTE):
            mask = ((nearest == i) & colored).astype("uint8") * 255
            arrays[panel + "_" + label] = thumbnail(mask)
    np.savez_compressed(args.out, **arrays)


class RemoteRanges(io.RawIOBase):
    """Seekable HDF5 read access. Log and verify each distinct 1-MiB source range."""

    def __init__(self, url):
        import requests
        self.url = url
        self.http = requests.Session()
        self.cache = OrderedDict()
        self.chunks = {}
        self.position = 0
        self.chunk_size = 1024 * 1024
        with self.http.get(url, headers={"Range": "bytes=0-7"}, timeout=45, stream=True) as response:
            response.raise_for_status()
            if response.status_code != 206 or response.content != b"\x89HDF\r\n\x1a\n":
                raise ValueError("Expected an HDF5 range response from " + url)
            self.length = int(response.headers["Content-Range"].split("/")[-1])
            self.etag = response.headers["ETag"]

    def close(self):
        self.http.close()
        super().close()

    def tell(self):
        return self.position

    def seek(self, offset, whence=0):
        base = (0, self.position, self.length)[whence]
        self.position = base + offset
        if self.position < 0:
            raise ValueError("Negative HTTP range seek")
        return self.position

    def readinto(self, target):
        start = self.position
        end = min(self.length, start + len(target))
        while self.position < end:
            key, within = divmod(self.position, self.chunk_size)
            if key not in self.cache:
                low = key * self.chunk_size
                high = min(self.length, low + self.chunk_size) - 1
                headers = {"Range": "bytes={}-{}".format(low, high)}
                with self.http.get(self.url, headers=headers, timeout=90, stream=True) as response:
                    response.raise_for_status()
                    if (response.status_code != 206 or response.headers["ETag"] != self.etag or
                            response.headers["Content-Range"] != "bytes {}-{}/{}".format(low, high, self.length)):
                        raise ValueError("Invalid or changed HTTP range for " + self.url)
                    data = response.content
                if len(data) != high - low + 1:
                    raise ValueError("Truncated HTTP range for " + self.url)
                self.cache[key] = data
                self.chunks[key] = {"first": low, "last": high, "sha256": digest(data)}
                if len(self.cache) > 32:
                    self.cache.popitem(last=False)
            data = self.cache[key]
            n = min(end - self.position, len(data) - within)
            target[self.position-start:self.position-start+n] = data[within:within+n]
            self.position += n
        return self.position - start


def region(mask, cv):
    b = mask.astype("uint8") * 255
    b = cv.morphologyEx(b, cv.MORPH_CLOSE, np.ones((3, 3), np.uint8))
    b = cv.morphologyEx(b, cv.MORPH_OPEN, np.ones((2, 2), np.uint8))
    _, components, stats, _ = cv.connectedComponentsWithStats(b, connectivity=8)
    if len(stats) < 2:
        raise ValueError("Empty connected tissue mask")
    largest = 1 + np.argmax(stats[1:, cv.CC_STAT_AREA])
    y, x = np.where(components == largest)
    bounds = np.s_[y.min():y.max()+1, x.min():x.max()+1]
    tissue = (components[bounds] == largest).astype("uint8") * 255
    return cv.resize(tissue, (128, 128), interpolation=cv.INTER_AREA) > 90, bounds


def orient(a, turns, mirror):
    a = np.rot90(a, turns)
    return np.fliplr(a) if mirror else a


def iou(a, b):
    union = np.count_nonzero(a | b)
    return round(float(np.count_nonzero(a & b) / union), 5) if union else None


def warp(image, matrix, interpolation, cv):
    padded = np.pad(image, 16)
    return cv.warpAffine(padded, matrix, (160, 160), flags=interpolation | cv.WARP_INVERSE_MAP)


def registration(shapes, target, cv):
    candidates = []
    for dilation, (shape, bounds) in enumerate(shapes):
        for turns in range(4):
            for mirror in (False, True):
                raw = iou(orient(shape, turns, mirror), target)
                candidates.append((raw, dilation, turns, mirror))
    candidates.sort(reverse=True)
    best = None
    ref = np.pad(target.astype("float32"), 16)
    for raw, dilation, turns, mirror in candidates:
        if raw < candidates[0][0] - 0.10:
            break
        shape = orient(shapes[dilation][0], turns, mirror).astype("float32")
        matrix = np.eye(2, 3, dtype="float32")
        try:
            _, matrix = cv.findTransformECC(ref, np.pad(shape, 16), matrix, cv.MOTION_AFFINE,
                                            (cv.TERM_CRITERIA_EPS | cv.TERM_CRITERIA_COUNT, 75, 1e-6))
        except cv.error:
            continue
        singular = np.linalg.svd(matrix[:, :2], compute_uv=False)
        if singular.min() < 0.65 or singular.max() > 1.45 or np.linalg.det(matrix[:, :2]) <= 0:
            continue
        fitted = warp(shape, matrix, cv.INTER_NEAREST, cv) > 0.5
        overlap = iou(fitted, ref > 0)
        if best is None or overlap > best[0]:
            best = (overlap, raw, dilation, turns, mirror, matrix, fitted)
    if best is None:
        raw, dilation, turns, mirror = candidates[0]
        fitted = np.pad(orient(shapes[dilation][0], turns, mirror), 16)
        best = (raw, raw, dilation, turns, mirror, np.eye(2, 3, dtype="float32"), fitted)
    score, raw, dilation, turns, mirror, matrix, fitted = best
    quadrants = [iou(fitted[y:y+80,x:x+80], ref[y:y+80,x:x+80] > 0)
                 for y in (0, 80) for x in (0, 80)]
    return {"rigid_iou": candidates[0][0], "affine_iou": score, "affine_quadrant_iou": quadrants,
            "dilation": dilation, "quarter_turns": turns, "reflect": mirror}, matrix


def color_check(panel, images, ref, bounds, grid, target_labels, moving_bounds, fit, matrix, cv):
    """At fixed geometry, compare within-tissue label/color densities in 8x8 pixel tiles."""
    def resize(a, crop):
        return cv.resize(a[crop].astype("float32"), (128, 128), interpolation=cv.INTER_AREA)
    def project(a):
        a = orient(resize(a, moving_bounds), fit["quarter_turns"], fit["reflect"])
        return warp(a, matrix, cv.INTER_LINEAR, cv)
    def tile(a):
        return a.reshape(20, 8, 20, 8).mean(axis=(1, 3))
    within = np.pad(ref, 16)
    source_n = tile(project(grid) * within)
    image_n = tile(within)
    eligible = (image_n >= .5) & (source_n >= .25)
    out = {}
    for label, label_mask in target_labels.items():
        a = tile(project(label_mask) * within)[eligible] / source_n[eligible]
        image = np.pad(resize(images[panel + "_" + label] / 255, bounds), 16)
        b = tile(image * within)[eligible] / image_n[eligible]
        # Insufficient deposited category or colored ink cannot contribute reliable ranks.
        support = int(np.count_nonzero(b > .05))
        value = None
        if support >= 5 and np.count_nonzero(a > .05) >= 5 and a.std() > 0 and b.std() > 0:
            value = round(float(np.corrcoef(a, b)[0, 1]), 5)
        out[label] = {"correlation": value, "ink_tiles_above_5pct": support}
    return {"eligible_tiles": int(eligible.sum()), "labels": out}


def compare_section(name, images, cv):
    import h5py
    url = PORTAL + name + ".h5ad"
    with closing(RemoteRanges(url)) as src, h5py.File(src, "r") as h:
        obs = h["obs"]
        ids = obs[obs.attrs["_index"]][:]
        classes = [i.decode() for i in obs["labels"]["categories"][:]]
        codes = obs["labels"]["codes"][:]
        if len(ids) != len(codes) or codes.min() < -1 or codes.max() >= len(classes):
            raise ValueError("Invalid observation categories in " + name)
        labels = np.array([c if "mesen" not in c else "mesenchyme" for c in classes] + [""])[codes]
        chunks = [src.chunks[k] for k in sorted(src.chunks)]
        receipt = {"url": url, "file_bytes": src.length, "etag": src.etag, "ranges": chunks,
                   "range_bytes_excluding_8_byte_probe": sum(r["last"]-r["first"]+1 for r in chunks),
                   "spot_ids_lf_joined_utf8_sha256": digest(b"\n".join(ids)),
                   "labels_lf_joined_in_spot_order_utf8_sha256": digest("\n".join(labels).encode())}
    packed = np.asarray(ids, dtype="uint64")
    x = (packed >> 32).astype("int64")
    y = (packed & 0xffffffff).astype("int64")
    pitch = int(np.gcd.reduce(np.r_[np.diff(np.unique(x)), np.diff(np.unique(y))]))
    if pitch != 50 or len(np.unique(packed)) != len(packed):
        raise ValueError("Unexpected bin spacing or duplicate spot in " + name)
    x = (x - x.min()) // pitch
    y = (y - y.min()) // pitch
    grid = np.zeros((y.max()+1, x.max()+1), dtype="uint8")
    grid[y, x] = 1
    shapes = [region(grid, cv), region(cv.dilate(grid, np.ones((3, 3), np.uint8)), cv)]
    label_grids = {}
    for label in PALETTE:
        a = np.zeros_like(grid)
        a[y, x] = labels == label
        label_grids[label] = a
    result = {"spots": len(ids), "bin_pitch": pitch, "source": receipt, "panels": {}}
    for panel in PANELS:
        alignments = {}
        for threshold in THRESHOLDS:
            ref, ref_bounds = region(images[panel + "_minimum"] < threshold, cv)
            fit, matrix = registration(shapes, ref, cv)
            alignments[str(threshold)] = fit
            if threshold == 220:
                fit["matrix_inverse_map"] = matrix.astype("float64").round(7).tolist()
                landmarks = color_check(panel, images, ref, ref_bounds, grid, label_grids,
                                        shapes[fit["dilation"]][1], fit, matrix, cv)
        result["panels"][panel] = {"outline_by_ink_threshold": alignments,
                                   "color_at_threshold_220_registration": landmarks}
    return result


def interpretation(results):
    conclusions = {}
    for panel in PANELS:
        rankings = {}
        for key in ("rigid_iou", "affine_iou"):
            for threshold in THRESHOLDS:
                scores = {section: row["panels"][panel]["outline_by_ink_threshold"][str(threshold)][key]
                          for section, row in results.items()}
                rankings[key + "_" + str(threshold)] = max(scores, key=scores.get)
        winners = sorted(set(rankings.values()))
        conclusions[panel] = {"best_by_method_and_threshold": rankings,
                              "consistent_outline_candidate": winners[0] if len(winners) == 1 else None}
    return {
        "method": {
            "outline": "Downsample the minimum RGB channel to 160 x 160 by area. At each ink threshold close 3 x 3, open 2 x 2, keep the largest connected tissue region, crop its bounds and resize to 128 x 128. Compare both observed bins and a one-bin dilation, four quarter-turns and both reflections using intersection over union.",
            "affine": "Refine shape candidates within 0.10 of the largest unrefined overlap using OpenCV ECC affine registration. Accept positive determinants and singular values between 0.65 and 1.45. Compare pixel overlap across all eight sections.",
            "colors": "At the outline-only fit for threshold 220, assign original raster pixels to the nearest of six authors' RGB colors within Euclidean RGB distance 64. Compare deposited category fractions to colored ink fractions over 8 x 8 pixel tiles on a 160 x 160 padded canvas. Require at least 50% figure tissue and 25% source occupancy per tile. Pearson correlations require at least five tiles above 5% for both ink and category. Missing correlations indicate insufficient variation or support."
        },
        "panel_candidates": conclusions,
        "limits": [
            "Specimen identity is inferred from the published anatomy and deposited category patterns. The article gives no explicit specimen-to-panel crosswalk.",
            "The authors' example overlay batch selects C01939B2 for its pathways. It does not identify the provenance of every printed overlay.",
            "Rendering, layer order, tissue cropping and region stretching affect the overlap. Nearby tiles are spatially dependent. Correlations describe agreement and supply no statistical significance test.",
            "The deposited mesenchyme label pools subtypes. The artwork embeds arrow glyphs and cell colors. These comparisons do not recover spot-level signaling or an author-supplied vector field.",
            "Figure 7b specimen selection, pooling and numerical score denominator remain unresolved."
        ]
    }


def compare(args):
    import cv2
    import h5py
    import requests
    cv2.setNumThreads(1)
    with np.load(args.panels, allow_pickle=False) as saved:
        images = {key: saved[key] for key in saved.files}
    expected = {p + "_" + k for p in PANELS for k in ["minimum"] + list(PALETTE)}
    if set(images) != expected or any(x.shape != (160, 160) or x.dtype != np.uint8 for x in images.values()):
        raise ValueError("Invalid panel archive. Regenerate it from the source PDF")
    if digest(b"".join(images[key].tobytes() for key in sorted(images))) != PANEL_ARRAYS_SHA:
        raise ValueError("Panel thumbnails differ from the fixed source. Extract using pypdf 6.21.4 and Pillow 13.0.0")
    results = {name: compare_section(name, images, cv2) for name in SECTIONS}
    report = {"article_pdf": ARTICLE, "pdf_sha256": ARTICLE_SHA, "pdf_page_one_based": 12,
              "palette_source": PALETTE_SOURCE,
              "panel_array_sha256_c_order_uint8": {key: digest(images[key].tobytes()) for key in sorted(images)},
              "versions": {"opencv": cv2.__version__, "numpy": np.__version__,
                           "h5py": h5py.__version__, "requests": requests.__version__},
              "sections": results, "interpretation": interpretation(results)}
    args.out.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    first = sub.add_parser("extract")
    first.add_argument("--pdf", type=Path, help="Optional local copy of the original PDF")
    first.add_argument("--out", type=Path, required=True, help="Output .npz with derived panel thumbnails")
    second = sub.add_parser("compare")
    second.add_argument("--panels", required=True, type=Path)
    second.add_argument("--out", required=True, type=Path, help="Write per-section scores and range receipts as JSON")
    args = parser.parse_args()
    (extract if args.command == "extract" else compare)(args)
