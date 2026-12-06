#!/usr/bin/env python3
"""Replay two published mouse brain cells on a complete mm10 chromosome.

Use the pinned scHiCluster 1.3.2 environment for all commands. The prepare
step calls the original generate-scool workflow and independently checks each
input pixel from the two raw Juicer-short sources. The original step calls the
unaltered chromosome and aggregation CLI. The compare step runs the JAR.
"""

import argparse
import collections
import csv
import gzip
import hashlib
from importlib.metadata import version
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import urllib.request

import cooler
import numpy as np

CELLS = {
    "P053": (
        "CEMBA3C_MOp2C_R1_P1-1-F3-A1",
        193123,
        79290,
        "8abae782081e6295cb91f3875ae80fd6cfd364c33a517c1ec7cc8c839b70c221",
        "22dec63d77eddf6d052a49a5e090115e2d7a6d45994b572d081c531d2824b233",
    ),
    "P061": (
        "10E_HCV_3C_1-1-K6-A1",
        54285,
        56485,
        "68b7e60ba40864b3628d931d575d39b6a7002a38320b82d5c8ccdda740d6d599",
        "a8a012f3ec8c0c68c3508e98f6cf89e60993d3463323dc965c5f1671a36aacbf",
    ),
}
CHROM = "chr19"
LENGTH = 61431566
# resolution: (window, step, output distance)
SCALES = {
    100000: (500000000, 500000000, 500000000),
    25000: (500000000, 500000000, 10050000),
    10000: (30000000, 10000000, 5050000),
}
NEMO = "https://data.nemoarchive.org/biccn/grant/u19_cemba/ecker/epigenome/sncell/m3C-seq/mouse/processed/counts/"
SIZES = (
    "https://raw.githubusercontent.com/lhqing/wmb2023/ba30726842f200bc320d7cca0417ebe2d96fba61/"
    "mapping_pipeline/snm3C_example/mm10.main.chrom.sizes"
)
TABLES = {
    "P053": (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE240nnn/GSE240297/suppl/"
        "GSE240297_cell_24283_allspecies_meta.csv.gz"
    ),
    "P061": "https://pmc-oa-opendata.s3.amazonaws.com/PMC10719113.1/41586_2023_6805_MOESM6_ESM.csv",
}


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            sha.update(chunk)
    return sha.hexdigest()


def write_json(path, obj):
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    temp.replace(path)


def download(url, path):
    if path.exists():
        return
    temp = path.with_name(path.name + ".part")
    with urllib.request.urlopen(url, timeout=120) as response, temp.open("wb") as output:
        shutil.copyfileobj(response, output)
        size = response.headers.get("Content-Length")
    if size and temp.stat().st_size != int(size):
        raise IOError(f"Truncated download {url}")
    temp.replace(path)


def run(command, log):
    with log.open("w") as f:
        print(" ".join(map(str, command)), file=f, flush=True)
        subprocess.run(list(map(str, command)), stdout=f, stderr=subprocess.STDOUT, check=True)


def original_cli(tool):
    return Path(sys.executable).parent / tool


def cell_uri(root, res, cell):
    return f"{root}/input/contacts.{res // 1000}K.scool::/cells/{cell}"


def prepare(root):
    source, inputs = root / "source", root / "input"
    source.mkdir(exist_ok=True)
    inputs.mkdir(exist_ok=True)
    lengths = source / "mm10.main.chrom.sizes"
    download(SIZES, lengths)
    chroms = dict(line.split() for line in lengths.read_text().splitlines())
    if int(chroms[CHROM]) != LENGTH:
        raise ValueError("Unexpected mm10 chromosome length")
    (inputs / "chr19.chrom.sizes").write_text(f"{CHROM}\t{LENGTH}\n")
    table = inputs / "cell_table.tsv"
    stats = {"chromosome_sizes": {"url": SIZES, "sha256": digest(lengths)}, "cells": {}}
    all_pixels = {}
    with table.open("w") as out:
        for paper, (cell, cis, trans, tar_hash, member_hash) in CELLS.items():
            archive = source / (cell + ".3C.contact.tsv.tar")
            url = NEMO + archive.name
            download(url, archive)
            if digest(archive) != tar_hash:
                raise ValueError(f"Unexpected source TAR for {cell}")
            gz = source / (cell + ".3C.contact.tsv.gz")
            with tarfile.open(archive) as tar:
                members = [m for m in tar if m.isfile()]
                if len(members) != 1 or Path(members[0].name).name != gz.name:
                    raise ValueError(f"Unexpected archive members for {cell}")
                if not gz.exists():
                    with tar.extractfile(members[0]) as reader, gz.open("xb") as writer:
                        shutil.copyfileobj(reader, writer)
            if digest(gz) != member_hash:
                raise ValueError(f"Unexpected contact member for {cell}")
            print(cell, gz, sep="\t", file=out)
            metadata = source / TABLES[paper].rsplit("/", 1)[-1]
            download(TABLES[paper], metadata)
            read = gzip.open if metadata.suffix == ".gz" else open
            with read(metadata, "rt", encoding="utf-8-sig") as stream:
                records = [r for r in csv.DictReader(stream) if r["cell"] == cell]
            if len(records) != 1 or (int(records[0]["CisLongContact"]), int(records[0]["TransContact"])) != (
                cis,
                trans,
            ):
                raise ValueError(f"Published metadata differs for {cell}")
            observed = collections.Counter()
            distinct = set()
            with gzip.open(gz, "rt") as stream:
                for line in stream:
                    fields = line.rstrip().split("\t")
                    if len(fields) != 8:
                        raise ValueError(f"Invalid Juicer-short line for {cell}")
                    c1, p1, c2, p2 = fields[1], int(fields[2]), fields[5], int(fields[6])
                    observed["cis" if c1 == c2 else "trans"] += 1
                    if c1 == c2 and abs(p1 - p2) > 2500:
                        observed["cis_gt2500"] += 1
                        if c1 == CHROM and 0 < min(p1, p2) <= max(p1, p2) <= LENGTH:
                            observed["chr19_cis_gt2500"] += 1
                            distinct.add((p1, p2))
            if (observed["cis"], observed["trans"]) != (cis, trans):
                raise ValueError(f"Source contacts disagree with metadata for {cell}")
            observed["chr19_after_exact_coordinate_deduplication"] = len(distinct)
            all_pixels[cell] = {}
            for res in SCALES:
                all_pixels[cell][res] = collections.Counter(
                    tuple(sorted(((a - 1) // res, (b - 1) // res))) for a, b in distinct
                )
            stats["cells"][paper] = {
                "cell": cell,
                "source_url": url,
                "archive_bytes": archive.stat().st_size,
                "archive_sha256": tar_hash,
                "member_sha256": member_hash,
                "metadata_url": TABLES[paper],
                "metadata_sha256": digest(metadata),
                "metadata_counts": {"CisLongContact": cis, "TransContact": trans},
                "observed": dict(observed),
                "chr19_pixels": {},
            }
    input_scools = [inputs / f"contacts.{res // 1000}K.scool" for res in SCALES]
    if not all(path.is_file() for path in input_scools):
        if any(path.exists() for path in input_scools):
            raise ValueError("Partial scool preparation; select a fresh input directory")
        run(
            [
                original_cli("hicluster"),
                "generate-scool",
                "--contacts_table",
                table,
                "--output_prefix",
                inputs / "contacts",
                "--chrom_size_path",
                lengths,
                "--resolutions",
                *SCALES,
                "--cpu",
                1,
                "--min_pos_dist",
                2500,
            ],
            inputs / "prepare.log",
        )
    for paper, (cell, *_) in CELLS.items():
        for res in SCALES:
            cool = cooler.Cooler(cell_uri(root, res, cell))
            lo, hi = cool.extent(CHROM)
            pixels = cool.matrix(balance=False, as_pixels=True).fetch(CHROM)
            actual = {
                (int(x.bin1_id) - lo, int(x.bin2_id) - lo): int(x.count)
                for x in pixels.itertuples(index=False)
            }
            if hi - lo != math.ceil(LENGTH / res) or actual != all_pixels[cell][res]:
                raise ValueError(f"Independent raw pixel validation failed {cell} {res}")
            stats["cells"][paper]["chr19_pixels"][res] = {
                "bins": int(hi - lo),
                "nnz": len(actual),
                "sum": sum(actual.values()),
            }
    write_json(root / "study-input.json", stats)


def original(root, paper, res):
    cell = CELLS[paper][0]
    work = root / f"{paper}-{res}" / "original"
    work.mkdir(parents=True, exist_ok=True)
    ws, ss, dist = SCALES[res]
    run(
        [
            original_cli("hic-internal"),
            "impute-chromosome",
            "--scool_url",
            cell_uri(root, res, cell),
            "--chrom",
            CHROM,
            "--resolution",
            res,
            "--output_path",
            work / "chr19.hdf",
            "--pad",
            1,
            "--std",
            1,
            "--rp",
            0.5,
            "--tol",
            0.01,
            "--window_size",
            ws,
            "--step_size",
            ss,
            "--output_dist",
            dist,
            "--min_cutoff",
            1e-5,
        ],
        work / "impute.log",
    )
    run(
        [
            original_cli("hic-internal"),
            "aggregate-chromosomes",
            "--chrom_size_path",
            root / "input/chr19.chrom.sizes",
            "--resolution",
            res,
            "--input_dir",
            work,
            "--output_path",
            work / "imputed.cool",
        ],
        work / "aggregate.log",
    )


def compare(root, paper, res, jar, java):
    work = root / f"{paper}-{res}"
    cell = CELLS[paper][0]
    ws, ss, dist = SCALES[res]
    output = work / "native"
    run(
        [
            java,
            "-Xmx24g",
            "-jar",
            jar,
            "schicluster",
            "impute",
            "--input",
            cell_uri(root, res, cell),
            "--chromosome",
            CHROM,
            "--resolution",
            res,
            "--pad",
            1,
            "--std",
            1,
            "--rp",
            0.5,
            "--tol",
            0.01,
            "--window-size",
            ws,
            "--step-size",
            ss,
            "--output-dist",
            dist,
            "--min-cutoff",
            1e-5,
            "--out",
            output,
        ],
        work / "java.log",
    )
    ref = cooler.Cooler(str(work / "original/imputed.cool"))
    got = cooler.Cooler(str(output / "results/imputed.cool"))
    axes_equal = all(
        np.array_equal(ref.bins()[:][name].to_numpy(), got.bins()[:][name].to_numpy())
        for name in ("chrom", "start", "end")
    )
    if (
        ref.chromnames != [CHROM]
        or got.chromnames != [CHROM]
        or int(ref.chromsizes[CHROM]) != LENGTH
        or int(got.chromsizes[CHROM]) != LENGTH
        or ref.binsize != res
        or got.binsize != res
        or not axes_equal
    ):
        raise ValueError("Chromosome or bin axis differs")
    a, b = ref.pixels()[:], got.pixels()[:]

    def values(frame):
        if frame.duplicated(["bin1_id", "bin2_id"]).any() or not np.isfinite(frame["count"]).all():
            raise ValueError("Nonfinite or repeated output pixel")
        return frame.set_index(["bin1_id", "bin2_id"])["count"]

    va, vb = values(a), values(b)
    keys = va.index.union(vb.index)
    aa = va.reindex(keys, fill_value=0).to_numpy(dtype=np.float64)
    bb = vb.reindex(keys, fill_value=0).to_numpy(dtype=np.float64)
    delta = np.abs(aa - bb)
    tolerance = 2e-6 + 2e-5 * np.abs(aa)
    with (output / "results/windows.tsv").open() as f:
        windows = [
            {
                "start_bin": int(row["start_bin"]),
                "size_bins": int(row["size_bins"]),
                "iterations": int(row["iterations"]),
                "final_delta": float(row["final_delta"]),
                "converged": row["converged"] == "true",
            }
            for row in csv.DictReader(f, delimiter="\t")
        ]
    report = {
        "paper": paper,
        "cell": cell,
        "chromosome": CHROM,
        "length_bp": LENGTH,
        "resolution": res,
        "window_size": ws,
        "step_size": ss,
        "output_dist": dist,
        "cutoff": 1e-5,
        "windows": windows,
        "nonconverged_windows": sum(not window["converged"] for window in windows),
        "bins": int(ref.shape[0]),
        "original_nnz": len(va),
        "java_nnz": len(vb),
        "original_only": int(len(va.index.difference(vb.index))),
        "java_only": int(len(vb.index.difference(va.index))),
        "compared_union": len(keys),
        "absolute_tolerance": 2e-6,
        "relative_tolerance": 2e-5,
        "outside_tolerance": int(np.count_nonzero(delta > tolerance)),
        "max_abs_error": float(delta.max()),
        "max_abs_error_at_bin_pair": [int(v) for v in keys[int(np.argmax(delta))]],
        "mean_abs_error": float(delta.mean()),
        "rmse": float(np.sqrt(np.mean(delta**2))),
        "jar_sha256": digest(jar),
        "original_cool_sha256": digest(Path(ref.filename)),
        "java_cool_sha256": digest(Path(got.filename)),
    }
    report["passed"] = not any(report[k] for k in ("outside_tolerance", "original_only", "java_only"))
    write_json(work / "comparison.json", report)
    if not report["passed"]:
        raise ValueError(f"See {work / 'comparison.json'} for pixel discrepancies")


def summarize(root):
    comparisons = []
    for paper in CELLS:
        for resolution in SCALES:
            record = json.loads((root / f"{paper}-{resolution}/comparison.json").read_text())
            if (record["paper"], record["cell"], record["resolution"]) != (
                paper,
                CELLS[paper][0],
                resolution,
            ):
                raise ValueError("Unexpected paper, cell or resolution in comparison")
            comparisons.append(record)
    artifacts = {row["jar_sha256"] for row in comparisons}
    if len(artifacts) != 1:
        raise ValueError("The six study comparisons used different Java artifacts")
    report = {
        "schema_version": 1,
        "status": "PASS" if all(row["passed"] for row in comparisons) else "DISCREPANCY",
        "jar_sha256": artifacts.pop(),
        "driver_sha256": digest(Path(__file__)),
        "chromosome": CHROM,
        "length_bp": LENGTH,
        "comparisons": comparisons,
        "total_compared_union": sum(row["compared_union"] for row in comparisons),
        "scope": "Two distinct published mouse neural atlas cells, each reconstructed at the three reported distances and resolutions on complete chromosome 19. Numerical reference is the original version 1.3.2, run on the same recovered inputs with the documented reconstruction settings.",
        "published_output_availability": {
            "independent_input_counts": "Whole-cell cis and trans totals checked against GSE240297 and P061 Supplementary Table 3.",
            "single_cell_imputed_coolers": "Unavailable for the selected cells in examined public releases.",
            "P061": "Public subclass 10-kb and 100-kb imputed matrices aggregate multiple cells.",
            "P053": "Published cluster-level union loops in Supplementary Tables 22 through 25 are summarized separately in STUDY-LOOP-TABLES.json.",
        },
    }
    write_json(root / "STUDY-COMPARISON.json", report)
    if report["status"] != "PASS":
        raise ValueError("Numerical or sparse-coordinate differences remain; see STUDY-COMPARISON.json")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["prepare", "original", "compare", "summarize"])
    parser.add_argument("root", type=Path)
    parser.add_argument("--paper", choices=CELLS)
    parser.add_argument("--resolution", choices=SCALES, type=int)
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    if version("schicluster") != "1.3.2":
        parser.error("Use the pinned scHiCluster 1.3.2 Python environment")
    root = args.root.resolve()
    root.mkdir(parents=True, exist_ok=True)
    if args.stage == "prepare":
        prepare(root)
        return
    if args.stage == "summarize":
        summarize(root)
        return
    if args.paper is None or args.resolution is None:
        parser.error("select a paper and resolution")
    if args.stage == "original":
        original(root, args.paper, args.resolution)
    elif args.jar is None:
        parser.error("--jar required for native comparison")
    else:
        compare(root, args.paper, args.resolution, args.jar, args.java)


if __name__ == "__main__":
    main()
