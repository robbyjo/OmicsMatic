#!/usr/bin/env python3
"""Verify the P175 source objects and compare every rasterized pixel of the original and packaged PDFs."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def render(path, destination):
    details = subprocess.check_output(["pdfinfo", str(path)], encoding="utf-8", errors="replace")
    if not re.search(r"^Pages:\s+1\s*$", details, re.MULTILINE):
        raise ValueError(f"Expected one PDF page: {path}")
    subprocess.run(["pdftoppm", "-r", "95", "-f", "1", "-l", "1", "-singlefile",
                    str(path), str(destination)], check=True, capture_output=True)
    payload = destination.with_suffix(".ppm").read_bytes()
    header = re.match(rb"P6\s+(\d+)\s+(\d+)\s+255(?:\r\n|\n)", payload)
    if not header:
        raise ValueError("Unexpected Poppler RGB raster format")
    w, h = map(int, header.groups())
    pixels = payload[header.end():]
    if len(pixels) != 3 * w * h or min(pixels) == max(pixels):
        raise ValueError("Incomplete or blank raster")
    return w, h, pixels


def qualify(args):
    source = json.loads(args.object_check.read_bytes())
    expected = {"rs2072114": (462, [84, 23]), "rs34401996": (50, [92, 82, 1221])}
    if set(source) != set(expected):
        raise ValueError("Missing independently compared source locus")
    result = {"jar_sha256": digest(args.jar), "gviz_version": "1.46.1", "dpi": 95,
              "poppler": subprocess.run(["pdftoppm","-v"], capture_output=True, text=True).stderr.splitlines()[0],
              "panels": {}, "historical_edition_reported": False}
    for rs, (exons, points) in expected.items():
        row = source[rs]
        tracks = row["compared"]
        if (row["drawn_gene_boxes"] < 1 or tracks[-1]["positions_compared"] != exons or
                [t["positions_compared"] for t in tracks if t["kind"] == "DataTrack"] != points or
                any(t.get("maximum_absolute_difference", 0) > 1e-12 for t in tracks)):
            raise ValueError(f"Incomplete original Gviz object or gene-glyph comparison: {rs}")
        original = Path(args.original.format(rs=rs))
        candidate = Path(args.candidate.format(rs=rs))
        with TemporaryDirectory() as d:
            w, h, first = render(original, Path(d)/"source")
            cw, ch, second = render(candidate, Path(d)/"packaged")
            if (w, h) != (cw, ch) or first != second:
                raise ValueError(f"Rendered P175 region differs from the independent original Gviz figure: {rs}")
        result["panels"][rs] = {**row, "reference_pdf_sha256": digest(original),
            "packaged_pdf_sha256": digest(candidate), "raster_rgb_sha256": hashlib.sha256(first).hexdigest(),
            "width_pixels": w, "height_pixels": h, "differing_pixels": 0}
    result["all_rasters_exact"] = True
    result["scope"] = ("Independent regional comparisons using the authors' public S7/S8 tables and "
                       "a versioned curated RefSeq annotation. The historical Figure 6 plotting script "
                       "and original annotation snapshot were not provided.")
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--object-check", type=Path, required=True)
    p.add_argument("--original", required=True, help="path pattern containing {rs} for the direct R PDFs")
    p.add_argument("--candidate", required=True, help="path pattern containing {rs} for the packaged PDFs")
    p.add_argument("--report", type=Path, required=True)
    qualify(p.parse_args())
