"""Compare P003's deposited H1 SPIN and compartment tracks to 4DN and Figure 7f."""
import argparse
from collections import Counter
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile

import numpy as np
from PIL import Image
import pymupdf

from study_h1 import LO, HI, NAMES


SPIN = "input_data/SPIN/H1_SPIN_merge.bed"
PC1 = ("input_data/PCA/H1hESC2.5_balanced_genomewide_25000_norm_dist_coer_zscore_"
       "pearson_eigvec_restore_update_reorient_v2_2_17_2022.bedgraph")


def get_members(archive):
    found = {}
    with tarfile.open(archive, "r|gz", bufsize=1024**2) as packed:
        for member in packed:
            if member.name in (SPIN, PC1):
                assert member.isfile() and member.name not in found and member.size < 10_000_000
                found[member.name] = packed.extractfile(member).read()
    assert set(found) == {SPIN, PC1}
    return found


def spin_profile(data, positions):
    intervals = []
    for line in data.decode().splitlines():
        chrom, start, end, name = line.split()[:4]
        if chrom == "chr2" and int(start) < HI and int(end) > LO:
            assert name in NAMES
            intervals.append((int(start), int(end), name))
    intervals.sort()
    assert all(left[1] <= right[0] for left, right in zip(intervals, intervals[1:]))
    values = [next((s for a, b, s in intervals if a <= x < b), "") for x in positions]
    return intervals, np.array(values)


def compare(refs, inputs):
    file_4dn = gzip.decompress((refs / "4DNFI22FB8HD.bed.gz").read_bytes())
    with pymupdf.open(refs / "P003.pdf") as doc:
        page = doc[13]
        swatches = sorted(
            (d for d in page.get_drawings() if 413 < d["rect"].y0 < 429 and
             320 < d["rect"].x0 < 447 and d["fill"] and 3 < d["rect"].width < 3.4),
            key=lambda d: (round(d["rect"].x0 / 5), d["rect"].y0))
        assert len(swatches) == len(NAMES) == 9
        palette = np.rint(np.array([d["fill"] for d in swatches]) * 255).astype(int)
        resource = next(x for x in page.get_image_info(xrefs=True) if (x["width"], x["height"]) == (968, 394))
        image = np.array(Image.open(io.BytesIO(doc.extract_image(resource["xref"])["image"])).convert("RGB"), dtype=int)
    columns = np.arange(4, 964)
    positions = LO + (columns - 3 + 0.5) * (HI - LO) / 962
    colors = np.array(NAMES)[((image[244, columns, None] - palette[None]) ** 2).sum(axis=2).argmin(axis=1)]
    author_rows, author = spin_profile(inputs[SPIN], positions)
    current_rows, current = spin_profile(file_4dn, positions)
    records = []
    for label, rows, profile in [("author_archive", author_rows, author), ("4DNFI22FB8HD", current_rows, current)]:
        called = profile != ""
        records.append(dict(source=label, viewport_intervals=len(rows),
                            covered_raster_columns=int(called.sum()),
                            exact_named_figure_color=int(((profile == colors) & called).sum()),
                            observed_raster_states=dict(Counter(profile[called]))))
    pc_equal = inputs[PC1] == (refs / "4DNFIOUDCJRH.txt").read_bytes()
    assert pc_equal
    return dict(status="PASS",source_record="https://doi.org/10.5281/zenodo.17467184",
                member_sha256={name:hashlib.sha256(data).hexdigest() for name,data in inputs.items()},
                authors_compartment_track_byte_identical_to_4DNFIOUDCJRH=pc_equal,
                authors_state_track_byte_identical_to_decompressed_4DNFI22FB8HD=(inputs[SPIN] == file_4dn),
                authors_and_4dn_state_intervals_identical_in_view=(author_rows == current_rows),
                region_bed=["chr2", LO, HI], raster_columns=len(columns), spin_comparisons=records,
                author_and_4dn_matching_raster_states=int(((author == current) & (author != "")).sum()),
                scope="Two tracks in Fig. 7f. The nine original vector legend swatches identify the printed state categories. Each raster column contributes its genomic midpoint in the published viewport.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    inputs = get_members(args.refs / "P003-input_data.tar.gz")
    args.out.write_text(json.dumps(compare(args.refs, inputs), indent=2) + "\n")
