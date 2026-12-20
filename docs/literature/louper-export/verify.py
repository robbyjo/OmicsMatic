# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify loupe-tools prepare on the pinned PBMC3k MEX with independent R/Matrix checks.

Python 3.11+ and the standard library suffice for the driver. The supplied Rscript
must have Matrix available. The synthetic annotations exercise barcode joins only.
This verifier neither invokes a Loupe converter nor inspects a licensed product.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import shutil
import subprocess
import tarfile
import tempfile


PIN = "847d6ebd9a1ec9a768f2be7e40ca42cbfe75ebeb6d76a4c24167041699dc28b5"
PREFIX = "filtered_gene_bc_matrices/hg19/"
MEMBERS = ("matrix.mtx", "barcodes.tsv", "genes.tsv")
TABLES = ("matrix.mtx", "features.tsv", "barcodes.tsv", "cell-totals.tsv",
          "clusters.tsv", "projections.tsv")
FEATURES, CELLS, ENTRIES = 32738, 2700, 2286884


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def unpack(archive, source):
    payload = archive.read_bytes()
    require(hashlib.sha256(payload).hexdigest() == PIN, "PBMC3k archive SHA-256 mismatch")
    source.mkdir()
    with tarfile.open(fileobj=io.BytesIO(payload), mode="r:gz") as bundle:
        for name in MEMBERS:
            matches = [m for m in bundle.getmembers() if m.name == PREFIX + name]
            require(len(matches) == 1 and matches[0].isfile(), f"Expected one original {name}")
            with bundle.extractfile(matches[0]) as reader, (source / name).open("xb") as writer:
                shutil.copyfileobj(reader, writer)


def lines(path):
    return path.read_text(encoding="utf-8").splitlines()


def control_tables(source, cells):
    """Return the expected matrix-order text while staging two different input permutations."""
    labels = ("NA", "Control A", "007", "β细胞")
    groups = [f"{cell}\t{labels[i % 4]}\t{i % 17:03d}" for i, cell in enumerate(cells)]
    coords = [
        f"{cell}\t{(i - 1350) / 8:.3f}\t{(i % 29) / 16:.4f}"
        f"\t{(i % 73) - 36}\t{-i / 32:.5f}"
        for i, cell in enumerate(cells)
    ]
    expected = {}
    for name, header, rows, step, offset in (
        ("clusters.tsv", "barcode\tControl\tCode", groups, 7, 13),
        ("projections.tsv", "barcode\tFirst_1\tFirst_2\tSecond_1\tSecond_2", coords, 11, 23),
    ):
        # Each multiplier is coprime to 2700, so each barcode appears exactly once.
        order = [(step * i + offset) % CELLS for i in range(CELLS)]
        require(len(set(order)) == CELLS, "Control permutation is incomplete")
        with (source / name).open("x", encoding="utf-8", newline="\n") as stream:
            stream.write(header + "\n")
            for i in order:
                stream.write(rows[i] + "\n")
        expected[name] = [header, *rows]
    return expected


# Regenerate expectations from the original barcodes and their ordinal indices.
# No Java-generated table serves as a reference for the serialized R object.
R_CHECK = r"""
suppressPackageStartupMessages(library(Matrix))
if (!isTRUE(l10n_info()[["UTF-8"]])) {
    locale <- if (.Platform$OS.type=="windows") ".UTF-8" else "C.UTF-8"
    invisible(Sys.setlocale("LC_CTYPE", locale))
}
cells <- readLines("source/barcodes.tsv", encoding="UTF-8")
genes <- readLines("source/genes.tsv", encoding="UTF-8")
ids <- sub("\t.*$", "", genes)
raw <- Matrix::readMM("source/matrix.mtx")
source_mat <- as(raw, "CsparseMatrix")
stopifnot(identical(dim(source_mat), c(32738L, 2700L)),
          length(raw@x) == 2286884L, length(source_mat@x) == 2286884L,
          all(source_mat@x > 0), all(source_mat@x == trunc(source_mat@x)),
          !anyDuplicated(ids), !anyDuplicated(cells))

check_sparse <- function(mat) {
    stopifnot(inherits(mat, "dgCMatrix"), validObject(mat),
              identical(mat@Dim, source_mat@Dim),
              identical(mat@p, source_mat@p), identical(mat@i, source_mat@i),
              identical(mat@x, source_mat@x))
}
prepared <- Matrix::readMM("work/matrix.mtx")
stopifnot(length(prepared@x) == length(raw@x))
check_sparse(as(prepared, "CsparseMatrix"))

totals <- readLines("work/cell-totals.tsv", encoding="UTF-8")
reference <- paste(cells, as.integer(Matrix::colSums(source_mat)),
                   diff(source_mat@p), sep="\t")
stopifnot(identical(totals, c("barcode\tcounts\tdetected", reference)))

obj <- readRDS("work/loupe-inputs.rds")
fields <- c("count_mat", "feature_ids", "clusters", "projections")
stopifnot(is.list(obj), !anyDuplicated(names(obj)), all(fields %in% names(obj)))
mat <- obj[["count_mat"]]
check_sparse(mat)
stopifnot(identical(rownames(mat), ids), identical(colnames(mat), cells),
          identical(unname(obj[["feature_ids"]]), ids))

i <- seq_along(cells) - 1L
groups <- list(Control=c("NA", "Control A", "007", intToUtf8(c(946,32454,32990)))[i %% 4L + 1L],
               Code=sprintf("%03d", i %% 17L))
clusters <- obj[["clusters"]]
stopifnot(is.list(clusters), identical(names(clusters), names(groups)))
for (name in names(groups)) {
    f <- clusters[[name]]
    stopifnot(is.factor(f), !anyNA(f), identical(names(f), cells),
              identical(unname(as.character(f)), groups[[name]]),
              setequal(levels(f), groups[[name]]))
}
coords <- list(First=cbind((i - 1350) / 8, (i %% 29) / 16),
               Second=cbind((i %% 73) - 36, -i / 32))
projections <- obj[["projections"]]
stopifnot(is.list(projections), identical(names(projections), names(coords)))
for (name in names(coords)) {
    p <- projections[[name]]
    stopifnot(is.matrix(p), is.numeric(p), all(is.finite(p)),
              identical(rownames(p), cells), identical(colnames(p), paste0(name, "_", 1:2)),
              identical(dim(p), c(2700L, 2L)),
              identical(as.numeric(p), as.numeric(coords[[name]])))
}
writeLines(c(sprintf("%.0f", sum(source_mat@x)), as.character(getRversion()),
             as.character(packageVersion("Matrix"))), "checked.txt")
"""


def verify(args, root):
    source, work = root / "source", root / "work"
    unpack(args.archive, source)
    cells = lines(source / "barcodes.tsv")
    genes = lines(source / "genes.tsv")
    require(len(cells) == len(set(cells)) == CELLS, "Expected 2700 distinct original barcodes")
    require(len(genes) == FEATURES and all(row.count("\t") == 1 for row in genes),
            "Expected 32738 original gene ID/name pairs")
    expected = control_tables(source, cells)
    expected.update({"features.tsv": genes, "barcodes.tsv": cells})
    originals = {p.name: digest(p) for p in source.iterdir()}
    jar_hash = digest(args.jar)
    subprocess.run([
        args.java, "-Xmx2g", "-jar", args.jar, "loupe-tools", "prepare",
        "--matrix", source / "matrix.mtx", "--features", source / "genes.tsv",
        "--barcodes", source / "barcodes.tsv", "--clusters", source / "clusters.tsv",
        "--projections", source / "projections.tsv", "--rscript", args.rscript,
        "--out", work, "--no-log", "--no-config",
    ], cwd=root, check=True)
    require(digest(args.jar) == jar_hash, "JAR changed during verification")
    for name, original in originals.items():
        require(digest(source / name) == original, f"Input changed during preparation: {name}")
    for name, rows in expected.items():
        require(lines(work / name) == rows, f"Incorrect content or row order in {name}")
    with (work / "matrix.mtx").open("r", encoding="ascii") as matrix:
        require(matrix.readline().strip() == "%%MatrixMarket matrix coordinate integer general",
                "Expected integer Matrix Market output")
        require(matrix.readline().split() == list(map(str, (FEATURES, CELLS, ENTRIES))),
                "Incorrect prepared matrix dimensions")
        require(sum(1 for _ in matrix) == ENTRIES, "Incorrect prepared matrix length")

    script = root / "check.R"
    script.write_text(R_CHECK, encoding="utf-8", newline="\n")
    subprocess.run([args.rscript, "--vanilla", script], cwd=root, check=True)
    total, r_version, matrix_version = lines(root / "checked.txt")
    return {
        "status": "PASS",
        "source_sha256": PIN,
        "jar_sha256": jar_hash,
        "verifier_sha256": digest(Path(__file__)),
        "features": FEATURES, "cells": CELLS, "entries": ENTRIES, "total": int(total),
        "table_hashes": {name: digest(work / name) for name in TABLES},
        "member_hashes": {name: originals[name] for name in MEMBERS},
        "r_version": r_version, "matrix_version": matrix_version,
        "rds_sparse_slots_checked": ["Dim", "p", "i", "x"],
        "annotation_source": "synthetic barcode matching controls only",
        "cluster_columns": 2, "projection_pairs": 2,
        "licensed_execution": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "archive", "rscript", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must name a new JSON file")
    for key in ("java", "jar", "archive", "rscript"):
        setattr(args, key, getattr(args, key).resolve(strict=True))
    with tempfile.TemporaryDirectory(prefix="loupe-verify-") as scratch:
        report = verify(args, Path(scratch).resolve())
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")


if __name__ == "__main__":
    main()
