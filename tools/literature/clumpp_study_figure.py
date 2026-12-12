"""Use the released supplementary figure and Table S1 to identify the P180 panel."""
import argparse
import collections
import gzip
import hashlib
import itertools
import json
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

GROUPS = ("Western", "Central", "Sasun", "Eastern")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table_groups(xlsx):
    with zipfile.ZipFile(xlsx) as workbook:
        strings = ["".join(x.itertext()) for x in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    group = None
    result, sources = {}, collections.Counter()
    for row in sheet.findall(".//{*}row"):
        fields = {re.sub(r"\d+", "", c.get("r")): strings[int(c.findtext("{*}v"))]
                  if c.get("t") == "s" else c.findtext("{*}v")
                  for c in row.findall("{*}c") if c.findtext("{*}v")}
        if len(fields) == 1 and fields.get("A") in {g + " Armenians" for g in GROUPS}:
            group = fields["A"].split()[0]
        elif group and fields.get("P"):
            sample = fields["A"]
            if sample in result:
                raise ValueError("Duplicate WGS sample in Table S1")
            result[sample] = "Sasun" if fields.get("B") == "Sasun" else group
            sources[fields["P"]] += 1
    return result, sources


def color(rgb):
    r, g, b = rgb
    if max(rgb) < 64:
        return "black"
    if b > 120 and b > 1.7 * r and g > r + 70:
        return "blue"
    if r > 180 and g > 80 and b < 185 and r > g + 35 and g > b + 30:
        return "orange"
    return "other"


def spans(values):
    result = []
    start = 0
    for value, group in itertools.groupby(values):
        length = sum(1 for _ in group)
        result.append((start, start + length, value))
        start += length
    return result


def raster_bars(pdf, counts):
    import pypdf
    from PIL import Image
    image = pypdf.PdfReader(pdf).pages[3].images[0].image.convert("RGBA")
    background = Image.new("RGBA", image.size, "white")
    background.alpha_composite(image)
    image = background.convert("RGB")
    if image.size != (1950, 1030):
        raise ValueError("Expected the deposited S3A/B raster")
    horizontal = spans(color(image.getpixel((x, 460))) for x in range(image.width))
    rules = [(a + b - 1) / 2 for a, b, label in horizontal if label == "black" and b - a >= 5 and a > 1100]
    if len(rules) != 5:
        raise ValueError("Expected two borders and three population boundaries")
    vertical = spans(color(image.getpixel((1351, y))) for y in range(image.height))
    axis = [(a, b) for a, b, label in vertical if label == "black" and b - a >= 4]
    if len(axis) != 2:
        raise ValueError("Could not identify upper and lower plot borders")
    top, bottom = axis[0][1], axis[1][0]
    # Estimate bar width from color transitions inside the four blocks.
    gaps = []
    for lo, hi in itertools.pairwise(rules):
        changes = []
        previous = None
        for x in range(int(lo) + 7, int(hi) - 6):
            height = sum(color(image.getpixel((x, y))) == "orange" for y in range(top, bottom))
            if previous is not None and abs(height - previous) > 7:
                if changes and x - changes[-1][-1] <= 2:
                    changes[-1].append(x)
                else:
                    changes.append([x])
            previous = height
        centers = [statistics.mean(edge) for edge in changes]
        gaps.extend(b - a for a, b in itertools.pairwise(centers))
    median_gap = statistics.median(gaps)
    observed_pitch = sum(gaps) / sum(round(gap / median_gap) for gap in gaps)
    measured_n = round((rules[-1] - rules[0]) / observed_pitch)
    if measured_n != sum(counts.values()):
        raise ValueError("Observed color transitions and WGS group sizes differ")
    pitch = (rules[-1] - rules[0]) / measured_n
    inferred = [round((hi - lo) / pitch) for lo, hi in itertools.pairwise(rules)]
    if inferred != [counts[g] for g in GROUPS]:
        raise ValueError("Figure group widths and Table S1 have different sample counts")
    values = {}
    for group, lo, hi in zip(GROUPS, rules, rules[1:]):
        n = counts[group]
        values[group] = []
        for i in range(n):
            x = round(lo + (i + 0.5) * (hi - lo) / n)
            pixels = collections.Counter(color(image.getpixel((x, y))) for y in range(top, bottom))
            solid = pixels["orange"] + pixels["blue"]
            if solid < bottom - top - 4:
                raise ValueError("Unexpected unclassified pixels at an individual bar center")
            values[group].append(pixels["orange"] / solid)
    metadata = dict(raster_size=list(image.size), page_number=4, panel="Figure S3B",
                    plotted_group_order=list(GROUPS), horizontal_rule_centers=rules,
                    first_colored_row=top, last_colored_row=bottom-1,
                    usable_vertical_pixels=bottom-top, measured_total_bars=measured_n,
                    measured_bar_pitch_pixels=observed_pitch, informative_interedge_distances=len(gaps),
                    sort_within_group=True,
                    component="orange", expected_graphical_precision="approximately one colored pixel")
    return values, metadata


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--supplement", type=Path, required=True)
    parser.add_argument("--wgs-table", type=Path, required=True)
    parser.add_argument("--vcf", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    groups, sources = table_groups(args.wgs_table)
    with gzip.open(args.vcf, "rt") as stream:
        ids = next(row for row in stream if row.startswith("#CHROM")).rstrip().split("\t")[9:]
    if len(ids) != len(set(ids)) or set(ids) != set(groups):
        raise ValueError("VCF and Table S1 WGS participants differ")
    counts = collections.Counter(groups.values())
    bars, meta = raster_bars(args.supplement, counts)
    out = dict(sources={"supplement_sha256":sha(args.supplement), "table_s1_sha256":sha(args.wgs_table),
                        "vcf_sha256":sha(args.vcf)}, study_counts=dict(sources), group_sizes=dict(counts),
               figure=meta, figure_orange_means={g: statistics.mean(v) for g,v in bars.items()})
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(out, stream, indent=2); stream.write("\n")


if __name__ == "__main__":
    main()
