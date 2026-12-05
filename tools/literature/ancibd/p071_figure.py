"""Read printed group-level fractions in Extended Data Fig. 4 independently of the study workbook."""

import argparse
from collections import Counter
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import re

import numpy as np
from PIL import Image, ImageDraw, ImageOps
import pymupdf
import tesserocr

PDF_SHA = "d33c7bf4c0be4dd338f69b988e825425167c86be195591edb1d478fd28065f16"
SITE = [
    ("Miaoliang", 1),
    ("Wuzhuangguoliang", 9),
    ("Muzhuzhuliang", 2),
    ("Shengedaliang", 8),
    ("Xinhua", 8),
    ("Zhaishan", 7),
    ("Shimao_DM", 5),
    ("Shimao_HCT", 17),
    ("Shimao_HJGD", 16),
    ("Shimao_HYW", 3),
    ("Shimao_MHL", 1),
    ("Zhoujiazhuang", 31),
]
STATUS = [
    ("Shimao_DM|Sacrificed", 5),
    ("Shimao_HCT|Sacrificed", 6),
    ("Shimao_HJGD|Sacrificed", 6),
    ("Zhaishan|Sacrificed", 2),
    ("Shimao_HCT|Tomb owner", 2),
    ("Shimao_HJGD|Tomb owner", 3),
    ("Zhaishan|Tomb owner", 2),
    ("Miaoliang|NR", 1),
    ("Wuzhuangguoliang|NR", 9),
    ("Shimao_HCT|NR", 9),
    ("Shimao_HJGD|NR", 7),
    ("Shimao_HYW|NR", 3),
    ("Shimao_MHL|NR", 1),
    ("Zhaishan|NR", 3),
    ("Muzhuzhuliang|NR", 2),
    ("Shengedaliang|NR", 8),
    ("Xinhua|NR", 8),
    ("Zhoujiazhuang|NR", 31),
]
# Broad bounding rectangles on the original 4,335 x 4,950 embedded figure.
# Exact cell edges are recovered independently from long neutral-colour grid lines.
PANELS = {
    "a": (STATUS, 8, (50, 140, 1675, 1820)),
    "b": (SITE, 8, (2470, 135, 3860, 1570)),
    "c": (STATUS, 12, (50, 2570, 1675, 4260)),
    "d": (SITE, 12, (2470, 2580, 3860, 4035)),
}


def centers(projection, offset):
    idx = np.flatnonzero(projection > 0.64)
    return [
        int(group.mean()) + offset
        for group in np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
        if len(group)
    ]


def read_cell(api, rgb, box, denominator):
    x, y, X, Y = box
    choices = []
    for margin, threshold, scale in [
        (2, 150, 3),
        (1, 188, 3),
        (2, 116, 4),
        (1, 160, 2),
    ]:
        crop = rgb[y + 5 : Y - 4, x + margin : X - margin + 1]
        ink = np.max(crop, axis=2) < threshold
        ys, xs = np.where(ink)
        if not len(xs):
            continue
        monochrome = Image.fromarray(np.where(ink, 0, 255).astype("uint8")).crop(
            (xs.min(), ys.min(), xs.max() + 1, ys.max() + 1)
        )
        mono = monochrome.resize(
            (monochrome.width * scale, monochrome.height * scale),
            Image.Resampling.LANCZOS,
        )
        api.SetImage(ImageOps.expand(mono, border=18, fill=255))
        result = api.GetUTF8Text().strip()
        m = re.fullmatch(r"(\d+)/(\d+)", result)
        if m and int(m[2]) == denominator and int(m[1]) <= denominator:
            choices.append((int(m[1]), api.MeanTextConf()))
    return choices


def read(pdf, data, output, contact_sheet=None):
    blob = pdf.read_bytes()
    if sha256(blob).hexdigest() != PDF_SHA:
        raise ValueError("Expected the issue PDF archived by PMC.")
    with pymupdf.open(stream=blob, filetype="pdf") as doc:
        page = doc[17]
        images = page.get_images()
        if len(images) != 1 or images[0][2:4] != (4335, 4950):
            raise ValueError("Unexpected Extended Data Fig. 4 image.")
        rgb = np.array(
            Image.open(BytesIO(doc.extract_image(images[0][0])["image"])).convert("RGB")
        )
    if (
        sha256((data / "eng.traineddata").read_bytes()).hexdigest()
        != "7d4322bd2a7749724879683fc3912cb542f19906c83bcc1a52132556427170b2"
    ):
        raise ValueError(
            "Expected the official English tessdata_fast model from tag 4.1.0."
        )
    uncoded = []
    maximum = rgb.max(axis=2)
    dark = (maximum < 170) & ((maximum - rgb.min(axis=2)) < 20)
    results = {}
    with tesserocr.PyTessBaseAPI(
        path=str(data.resolve()), lang="eng", psm=tesserocr.PSM.SINGLE_WORD
    ) as api:
        api.SetVariable("tessedit_char_whitelist", "0123456789/")
        for name, (groups, threshold, (x, y, X, Y)) in PANELS.items():
            sub = dark[y:Y, x:X]
            xs = centers(sub.mean(axis=0), x)
            ys = centers(sub.mean(axis=1), y)
            if len(xs) != len(groups) + 1 or len(ys) != len(groups) + 1:
                raise ValueError("Printed grid geometry changed.")
            readouts = {}
            for i, (_, size) in enumerate(groups):
                for j in range(i, len(groups)):
                    n = groups[j][1]
                    den = size * (size - 1) // 2 if i == j else size * n
                    directions = [(i, j)] if i == j else [(i, j), (j, i)]
                    votes = []
                    for a, b in directions:
                        votes.extend(
                            read_cell(
                                api, rgb, (xs[b], ys[a], xs[b + 1], ys[a + 1]), den
                            )
                        )
                    counts = Counter(v for v, c in votes)
                    # Require at least two settings agreeing with no conflicting valid reading.
                    # The single strongest reading must also exceed a fixed optical-confidence gate.
                    accepted = (
                        next(iter(counts))
                        if len(counts) == 1
                        and len(votes) >= 2
                        and max(c for _, c in votes) >= 55
                        else None
                    )
                    if accepted is None and contact_sheet:
                        # Show both symmetric printed entries so an operator can resolve clipped edge characters.
                        samples = []
                        for a, b in directions:
                            cx = (xs[b] + xs[b + 1]) // 2
                            cy = (ys[a] + ys[a + 1]) // 2
                            samples.append(
                                Image.fromarray(
                                    rgb[cy - 22 : cy + 22, cx - 64 : cx + 65]
                                )
                            )
                        uncoded.append((f"{name} {i} {j}", samples))
                    readouts[f"{i},{j}"] = {
                        "published_denominator_from_axis": den,
                        "optical_numerator": accepted,
                        "optical_readings": [list(pair) for pair in votes],
                    }
            results[name] = {
                "threshold_cm": threshold,
                "groups": groups,
                "figure_cells": readouts,
            }
    if contact_sheet and uncoded:
        sheet = Image.new("RGB", (6 * 150, ((len(uncoded) + 5) // 6) * 112), "white")
        draw = ImageDraw.Draw(sheet)
        for k, (label, patches) in enumerate(uncoded):
            cx = (k % 6) * 150
            cy = (k // 6) * 112
            draw.text((cx + 3, cy + 1), label, fill="black")
            for idx, patch in enumerate(patches):
                sheet.paste(patch, (cx + 3, cy + 18 + idx * 44))
        with contact_sheet.open("xb") as file:
            sheet.save(file, format="PNG")
    with output.open("x") as out:
        json.dump(results, out, indent=2)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("pdf", "tessdata", "output"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--contact-sheet",
        type=Path,
        help="Create a private PNG of unresolved cells for independent visual readback.",
    )
    a = p.parse_args()
    read(a.pdf, a.tessdata, a.output, a.contact_sheet)
