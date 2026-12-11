"""Compare completed full-study Figure 1J plots with per-field source replay and packaged RGB arrays."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import json
from pathlib import Path


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def measure(full, field, package):
    released = {(r["panel"], r["roi"]): r for r in read(package)}
    if len(released) != 417:
        raise ValueError("Incomplete packaged study inventory")
    if (full / "figure1j-rois.txt").read_bytes() != (field / "figure1j-rois.txt").read_bytes():
        raise ValueError("Full and field-specific original ROI selection differ")
    fields = (full / "figure1j-rois.txt").read_text().splitlines()
    if len(set(fields)) != 59:
        raise ValueError("Expected the authors' 59 unique Figure 1J ROIs")

    def compare(source, independent, count):
        values = read(source)
        if len(values) != count or values != read(independent):
            raise ValueError(f"Full-object and field source results differ at {source.name}")
        for row in values:
            key = (row["panel"], row["roi"])
            if row != released[key]:
                raise ValueError(f"Full-object and packaged result differ for {key}")
        return {"file": source.name, "sha256": sha(source), "rasters": len(values),
                "rgb_values": sum(int(r["rgb_values"]) for r in values)}

    paired = compare(full / "fig1e-reference.tsv", field / "fig1e-reference.tsv", 4)
    checks = []
    for roi in fields:
        source = full / f"direct-{roi}.tsv"
        independent = field / source.name
        if source.exists() and independent.exists():
            checks.append(dict(roi=roi, **compare(source, independent, 7)))
    if len(checks) < 8:
        raise ValueError("Fewer than eight completed full-object Figure 1J field controls")
    return dict(status="PASS", figure1e_paired=paired, full_study_figure1j_rois=len(checks),
                meaning_of_field_controls="Complete original SPE, cohort-preserving projection and packaged output must all have the same hashes.",
                literal_full_spe_completed_fields=sum((full / f"direct-{roi}.tsv").is_file() for roi in fields),
                cohort_projection_completed_fields=sum((field / f"direct-{roi}.tsv").is_file() for roi in fields),
                full_study_figure1j_raster_comparisons=sum(r["rasters"] for r in checks),
                full_study_figure1j_rgb_values=sum(r["rgb_values"] for r in checks),
                field_source_roster_sha256=sha(field / "figure1j-rois.txt"),
                packaged_hash_table_sha256=sha(package), fields=checks)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("full_reference", "field_reference", "packaged_hashes", "new_receipt"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    result = measure(args.full_reference, args.field_reference, args.packaged_hashes)
    with args.new_receipt.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
