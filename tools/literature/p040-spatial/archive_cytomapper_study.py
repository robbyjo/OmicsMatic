"""Preserve the validated public-study displays and numerical summaries in a private archive."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import hashlib
import io
import json
import os
import tarfile
from pathlib import Path


def digest(stream):
    checksum = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        checksum.update(block)
    return checksum.hexdigest()


def sha(path):
    with path.open("rb") as stream:
        return digest(stream)


def select_products(stage):
    files = {}

    def add(name, path):
        if name in files or not path.is_file() or path.is_symlink():
            raise ValueError(f"Missing, duplicated or linked study product: {name}")
        files[name] = path

    render = json.loads((stage / "render-result.json").read_bytes())
    brush = json.loads((stage / "brush-result.json").read_bytes())
    neighborhood = json.loads((stage / "neighborhood-k10/comparison.json").read_bytes())
    if any(record["status"] != "PASS" for record in (render, brush, neighborhood)):
        raise ValueError("Every study comparison must pass before retention")
    if render["raster_comparisons"] != 417 or render["figure1j_rois"] != 59:
        raise ValueError("Incomplete study figure inventory")
    expected = {(r["panel"], r["roi"]) for r in render["comparisons"]}
    source = stage / "packaged-real"
    with (source / "rendered.tsv").open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != len(expected) or {(r["panel"], r["roi"]) for r in rows} != expected:
        raise ValueError("Study image manifest differs from the comparison receipt")
    by_panel = {}
    for r in rows:
        panel, roi = r["panel"], r["roi"]
        directory = by_panel.setdefault(panel, source / (panel + "-" + roi))
        png = directory / (r["image_prefix"] + ".png")
        if sha(png) != r["png_sha256"]:
            raise ValueError(f"Study image changed since qualification: {png}")
        add(f"images/{panel}/{roi}.png", png)
    for panel, directory in by_panel.items():
        for name in ("runtime.tsv", "panel.pdf"):
            add(f"images/{panel}/{name}", directory / name)
    for roi in ("P007_9", "P016_8"):
        if sha(stage / "brush-tested" / roi / "gate.tsv") != brush["controls"][roi]["packaged_sha256"]:
            raise ValueError(f"Gate measurements changed since qualification: {roi}")
        for name in ("gate.tsv", "selected.tsv", "bounds.tsv", "gate-metadata.tsv"):
            add(f"gates/{roi}/{name}", stage / "brush-tested" / roi / name)
    k10 = stage / "neighborhood-k10/packaged"
    with (k10 / "runtime.tsv").open(encoding="utf8", newline="") as stream:
        krows = list(csv.DictReader(stream, delimiter="\t"))
    if [r["roi"] for r in krows] != [case["roi"] for case in neighborhood["cases"]]:
        raise ValueError("Reconstructed neighborhood ROI inventory differs from the comparison")
    for row in krows:
        add("reconstructed-k10/" + row["roi"] + ".png", k10 / (row["image_prefix"] + ".png"))
    for name in ("runtime.tsv", "panel.pdf"):
        add("reconstructed-k10/" + name, k10 / name)
    variants = (stage / "projected-control/reference.tsv", stage / "cohort-control/reference.tsv")
    reference = next((x for x in variants if x.is_file() and sha(x)==render["original_reference_sha256"]), None)
    if reference is None:
        raise ValueError("Original source hash table differs from the validated comparison")
    crosscheck = json.loads((stage / "field-equivalence.json").read_bytes())
    if crosscheck["status"]!="PASS" or crosscheck["full_study_figure1j_rois"]<8:
        raise ValueError("Eight or more complete-study field controls must be verified")
    for name, path in (
        ("validation/full-object-field-comparison.json", stage / "field-equivalence.json"),
        ("validation/frozen-whole-study-panels.json", stage / "frozen-panel-controls.json"),
        ("validation/full-object-source-controls.R", stage / "author-cohort.R"),
        ("validation/projected-cohort-source-controls.R", stage / "projected-original.R"),
        ("validation/roi-subset-negative-control.json", stage / "negative-field.json"),
        ("validation/subset-source-controls.R", stage / "roi-original.R"),
        ("validation/figure-comparison.json", stage / "render-result.json"),
        ("validation/gate-comparison.json", stage / "brush-result.json"),
        ("validation/reconstructed-k10.json", stage / "neighborhood-k10/comparison.json"),
        ("measurements/original-raster-hashes.tsv", reference),
        ("measurements/packaged-raster-hashes.tsv", source / "raster-hashes.tsv"),
        ("measurements/figure1j-rois.txt", stage / "cohort-control/figure1j-rois.txt"),
    ):
        add(name, path)
    return files


def archive(stage, target):
    os.umask(0o077)
    if not target.parent.is_dir() or target.exists() or target.is_symlink():
        raise ValueError("Choose a new private result directory inside an existing parent")
    files = select_products(stage)
    hashes = {name: (path.stat().st_size, sha(path)) for name, path in files.items()}
    manifest = "".join(f"{checksum}  {name}\n" for name, (_, checksum) in sorted(hashes.items())).encode("utf8")
    target.mkdir(mode=0o700)
    dest = target / "cytomapper-study-products.tar.gz"
    staging = target / (dest.name + ".partial")
    with tarfile.open(staging, "x:gz", compresslevel=1) as tar:
        for name, path in sorted(files.items()):
            tar.add(path, arcname=name, recursive=False)
        entry = tarfile.TarInfo("SHA256SUMS")
        entry.size = len(manifest)
        entry.mode = 0o600
        tar.addfile(entry, io.BytesIO(manifest))
    hashes["SHA256SUMS"] = (len(manifest), hashlib.sha256(manifest).hexdigest())
    seen = set()
    archive_hash = sha(staging)
    with tarfile.open(staging, "r:gz") as tar:
        for member in tar:
            if member.name in seen or member.name not in hashes or not member.isreg():
                raise ValueError(f"Unexpected archive member: {member.name}")
            with tar.extractfile(member) as stream:
                if (member.size, digest(stream)) != hashes[member.name]:
                    raise ValueError(f"Archive member verification failed: {member.name}")
            seen.add(member.name)
    if seen != set(hashes):
        raise ValueError("Incomplete study archive")
    os.link(staging, dest)
    if sha(dest) != archive_hash:
        raise ValueError("Complete archive checksum changed")
    staging.unlink()
    result = dict(status="PASS", archive=str(dest), bytes=dest.stat().st_size,
                  sha256=archive_hash, verified_regular_members=len(seen),
                  study_product_bytes=sum(x[0] for name, x in hashes.items() if name != "SHA256SUMS"),
                  sha256sums_sha256=hashes["SHA256SUMS"][1], source_matched_pngs=417,
                  reconstructed_k10_pngs=2, original_panel_pdfs=10, user_gate_fields=2,
                  privacy="Private host archive of results from published human study data.",
                  restore="Check SHA-256 of the archive, extract into a new directory, then run sha256sum -c SHA256SUMS there.")
    with (target / "receipt.json").open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(json.dumps(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("qualification_stage", type=Path)
    parser.add_argument("new_private_directory", type=Path)
    args = parser.parse_args()
    archive(args.qualification_stage, args.new_private_directory)
