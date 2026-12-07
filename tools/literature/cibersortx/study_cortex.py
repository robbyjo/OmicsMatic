"""Read the printed P046 heatmap and reconstruct two explicit reference-class mappings."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from collections import Counter
from pathlib import Path

import fitz
import numpy as np
from PIL import Image


LABELS = ["vRG", "tRG", "oRG", "AC", "OPC", "MG", "IPC", "EN"]
# SHA-256 of an independent visual transcription in row-major uint8 hundredths.
TRANSCRIPTION = "eba954ef3f997a9ed317e025788f8db0b75f26351da33bd64672e40234040e53"


def digit(image, row, column, decimal_place):
    # Native, unresampled image embedded in Extended Data Figure 1.
    x = round(1190 + (270 + column * 132.6) * 2620 / 1375)
    y = round(2890 + (40 + row * 28.2) * 1010 / 530)
    patch = image[y-27:y+26, x-48:x+49, :3].astype(float)
    background = np.median(np.concatenate((patch[:, :6].reshape(-1, 3),
                                           patch[:, -6:].reshape(-1, 3))), axis=0)
    white = 255 - background
    mask = (patch - background) @ white / (white @ white) > .45
    ink = np.where(mask[:, 13:32].sum(axis=1) > 2)[0]
    # The leading zero supplies each cell's baseline and horizontal origin.
    run = max(np.split(ink, np.flatnonzero(np.diff(ink) > 1) + 1), key=len)
    mask = mask[run.min():run.max() + 1]
    left = (np.where(mask[:, 5:34].sum(axis=0) > 1)[0] + 5).min()
    offset = int(left + 30.5 + 21.7 * decimal_place)
    glyph = Image.fromarray(mask[:, offset:offset + 22].astype("uint8") * 255)
    return np.asarray(glyph.resize((22, 32), Image.Resampling.BILINEAR), dtype=float) / 255


def printed_values(pdf):
    with fitz.open(pdf) as doc:
        page = doc[15]
        image = np.asarray(Image.open(io.BytesIO(doc.extract_image(page.get_images()[0][0])["image"])))
    assert image.shape[:2] == (3948, 4245)
    examples = [(0, 0), (0, 1), (0, 2), (2, 5), (0, 5),
                (3, 1), (5, 0), (8, 0), (6, 0), (5, 1)]
    templates = [digit(image, r, c, 1) for r, c in examples]
    result = np.zeros((14, 8), dtype="uint8")
    for i, j in np.ndindex(result.shape):
        for k, weight in enumerate((10, 1)):
            g = digit(image, i, j, k)
            errors = [min(np.abs(g - np.roll(t, shift, axis=1)).mean()
                          for shift in range(-2, 3)) for t in templates]
            result[i, j] += weight * np.argmin(errors)
    if hashlib.sha256(result.tobytes()).hexdigest() != TRANSCRIPTION:
        raise ValueError("Image decoding differs from the independent transcription")
    def tissue_color(i):
        y = round(2890 + (40 + i * 28.2) * 1010 / 530)
        return tuple(np.median(image[y-2:y+3, 1445:1450, :3], axis=(0, 1)))
    colors = {tissue_color(i): lab for i, lab in [(0, "MG"), (3, "OPC"), (6, "oRG"), (8, "vRG")]}
    assert len(colors) == 4
    groups = [colors[tissue_color(i)] for i in range(14)]
    return result, groups


def classify(label, organ):
    if label in ("vRG", "oRG", "tRG", "OPC", "Microglia"):
        return "MG" if label == "Microglia" else label
    if label.startswith(("EN-", "nEN-")):
        return "EN"
    if label.startswith("IPC-"):
        return "IPC"
    if organ == "methods" and label.startswith(("IN-", "nIN")):
        return "iN"
    if organ == "figure" and label == "Astrocyte":
        return "AC"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("paper_pdf", "expression", "metadata", "private_output"):
        ap.add_argument(name, type=Path)
    args = ap.parse_args()
    out = args.private_output
    out.mkdir(parents=True, exist_ok=False)
    values, groups = printed_values(args.paper_pdf)
    with (out / "relative.tsv").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["Mixture", *LABELS])
        for i, row in enumerate(values, 1):
            writer.writerow([f"printed-row-{i:02d}", *(f"{n/100:.2f}" for n in row)])
    (out / "groups.tsv").write_text("mixture\tgroup\n" + "".join(
        f"printed-row-{i:02d}\t{g}\n" for i, g in enumerate(groups, 1)))
    with args.metadata.open() as handle:
        cells = {row["Cell"]: row["WGCNAcluster"] for row in csv.DictReader(handle, delimiter="\t")}
    with gzip.open(args.expression, "rt") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")[1:]
        genes = sum(1 for line in handle)
    assert set(cells) == set(header) and len(cells) == len(header)
    reference = {}
    for scope in ("methods", "figure"):
        assignments = {label: classify(label, scope) for label in sorted(set(cells.values()))}
        with (out / f"{scope}-classes.tsv").open("w", newline="") as handle:
            w = csv.writer(handle, delimiter="\t", lineterminator="\n")
            w.writerow(["source", "phenotype"])
            w.writerows((a, b) for a, b in assignments.items() if b is not None)
        counts = Counter(assignments[c] for c in cells.values())
        excluded = counts.pop(None)
        reference[scope] = dict(original_cluster_labels_selected=sum(b is not None for b in assignments.values()),
                                cells=sum(counts.values()), unmapped_cells=excluded,
                                cells_per_phenotype=counts)
    summary = dict(printed_cell_types=LABELS, printed_mixtures=len(groups), printed_values=int(values.size),
                   original_rows_by_population=Counter(groups), independent_visual_transcription_sha256=TRANSCRIPTION,
                   printed_values_all_equal=True, printed_min_row_sum=float(values.sum(axis=1).min()/100),
                   printed_max_row_sum=float(values.sum(axis=1).max()/100), units="hundredths",
                   reference_genes=genes, original_reference_cells=len(cells), reference_cases=reference)
    (out / "aggregate.json").write_text(json.dumps(summary, indent=2) + "\n")


if __name__ == "__main__":
    main()
