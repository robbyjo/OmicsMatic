#!/usr/bin/env python3
"""Recheck four public DIETNETWORK population pairs using direct and packaged FST windows."""

import argparse
import csv
import gzip
import json
from pathlib import Path
import os
import shutil
import subprocess
import sys

try:
    import numpy as np
    from vcftools_p184_fst import dump_vcf, independent, read_cohort, sha256
except ModuleNotFoundError as error:
    if error.name not in {"h5py", "numpy"}:
        raise
    print(f"SKIPPED: missing Python package {error.name}. Use an approved Python environment with h5py and NumPy.", file=sys.stderr)
    sys.exit(3)

COHORT_SHA256 = "de42afa22af60210f84231f670ded7757083f5785f16af9e36e07aa5412340a0"
PAIRS = (("BEB", "PJL"), ("CHB", "CHS"), ("FIN", "IBS"), ("JPT", "YRI"))
WINDOW = 500000
STEP = 50000


def independent_windows(coords, fst, numerator, denominator):
    chromosomes = np.array([c for c, pos in coords])
    positions = np.array([int(pos) for c, pos in coords])
    windows = {}
    for chrom in dict.fromkeys(chromosomes):
        selected = chromosomes == chrom
        valid = selected & np.isfinite(fst)
        pos = positions[valid]
        if np.any(pos[1:] < pos[:-1]):
            raise ValueError(f"Expected position-sorted author variants within {chrom}")
        starts = np.arange(1, positions[selected].max() + 1, STEP)
        left = np.searchsorted(pos, starts)
        right = np.searchsorted(pos, starts + WINDOW)
        counts = right - left

        def sums(values):
            prefix = np.concatenate(([0.0], np.cumsum(values[valid], dtype=np.float64)))
            return prefix[right] - prefix[left]

        sum_fst = sums(fst)
        sum_a = sums(numerator)
        sum_total = sums(denominator)
        for i in np.flatnonzero(counts):
            key = (chrom, int(starts[i]), int(starts[i] + WINDOW - 1))
            windows[key] = (int(counts[i]), sum_a[i] / sum_total[i], sum_fst[i] / counts[i])
    return windows


def compare_table(path, expected):
    seen = set()
    maximum = np.zeros(2)
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            key = (row["CHROM"], int(row["BIN_START"]), int(row["BIN_END"]))
            if key not in expected or key in seen:
                raise ValueError(f"{path}: unexpected or duplicate window {key}")
            seen.add(key)
            count, weighted, mean = expected[key]
            if count != int(row["N_VARIANTS"]):
                raise ValueError(f"{path}: incorrect variant count at {key}")
            observed = [float(row["WEIGHTED_FST"]), float(row["MEAN_FST"])]
            maximum = np.maximum(maximum, np.abs(np.subtract(observed, [weighted, mean])))
    if seen != expected.keys() or not np.all(maximum <= 5.1e-7):
        raise ValueError(f"{path}: window keys or FST differ; maximum absolute errors {maximum}")
    return dict(windows=len(seen), weighted_max_abs=float(maximum[0]), mean_max_abs=float(maximum[1]))


def run(command, log):
    with log.open("w", encoding="utf-8") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cohort", type=Path, required=True, help="Published 1KGP_dataset.hdf5")
    parser.add_argument("--vcftools", type=Path, required=True, help="Original VCFtools 0.1.16 executable")
    parser.add_argument("--jar", type=Path, required=True, action="append", help="OmicsMatic JAR; repeat for two editions")
    parser.add_argument("--out", type=Path, required=True, help="New private work directory")
    args = parser.parse_args()
    missing = [str(path) for path in [args.cohort, args.vcftools, *args.jar] if not path.is_file()]
    if missing:
        print("SKIPPED: supply existing files for " + ", ".join(missing), file=sys.stderr)
        return 3
    if not os.access(args.vcftools, os.X_OK) or shutil.which("java") is None:
        print("SKIPPED: select an executable VCFtools 0.1.16 and add Java to PATH.", file=sys.stderr)
        return 3
    if sha256(args.cohort) != COHORT_SHA256:
        parser.error("The HDF5 checksum does not match the published 1KGP study matrix")
    binary = args.vcftools.resolve(strict=True)
    version = subprocess.check_output([binary, "--version"], text=True, stderr=subprocess.STDOUT)
    if "VCFtools (0.1.16)" not in version:
        parser.error(f"Expected VCFtools 0.1.16, received {version.strip()}")
    jars = [j.resolve(strict=True) for j in args.jar]
    args.out.mkdir(parents=True, exist_ok=False)
    genotypes, ids, groups, prefixes, coords, frequencies, heterozygosities, _ = read_cohort(args.cohort)
    result = {"cohort_sha256": COHORT_SHA256, "binary_sha256": sha256(binary), "jars": [sha256(j) for j in jars],
              "window_bp": WINDOW, "step_bp": STEP, "pairs": {}}
    for first, second in PAIRS:
        pair = f"{first}-{second}"
        dest = args.out / pair
        dest.mkdir()
        idx1, idx2 = groups[first], groups[second]
        pop1, pop2 = dest / "pop1.txt", dest / "pop2.txt"
        for file, group in ((pop1, idx1), (pop2, idx2)):
            file.write_text("".join(sample + "\n" for sample in ids[group]), encoding="utf-8")
        vcf = dest / "study.vcf.gz"
        with gzip.open(vcf, "wb", compresslevel=1) as stream:
            dump_vcf(stream, genotypes, ids, np.sort(np.concatenate([idx1, idx2])), prefixes)
        fst, numerator, denominator = independent(len(idx1), len(idx2), frequencies[first], frequencies[second],
                                                  heterozygosities[first], heterozygosities[second])
        valid = np.isfinite(fst)
        mean = float(fst[valid].mean())
        weighted = float(numerator[valid].sum() / denominator[valid].sum())
        expected = independent_windows(coords, fst, numerator, denominator)
        run([binary, "--gzvcf", vcf, "--weir-fst-pop", pop1, "--weir-fst-pop", pop2,
             "--fst-window-size", str(WINDOW), "--fst-window-step", str(STEP), "--out", dest / "original"],
            dest / "original.console")
        outcomes = {"original": compare_table(dest / "original.windowed.weir.fst", expected)}
        for i, jar in enumerate(jars, 1):
            name = f"package-{i}"
            output = dest / name
            run(["java", "-Xmx2g", "-jar", jar, "vcftools", "fst-windows", "--input", vcf,
                 "--pop1", pop1, "--pop2", pop2, "--window", str(WINDOW), "--step", str(STEP),
                 "--out", output, "--no-config", "--no-log"], dest / f"{name}.console")
            outcomes[name] = compare_table(output / "windows.tsv", expected)
            with (output / "summary.tsv").open(encoding="utf-8") as stream:
                summary, = csv.DictReader(stream, delimiter="\t")
            if (int(summary["SITES"]) != len(coords) or int(summary["DEFINED_SITES"]) != int(valid.sum())
                    or abs(float(summary["MEAN_FST"]) - mean) > 1e-9
                    or abs(float(summary["WEIGHTED_FST"]) - weighted) > 1e-9):
                raise ValueError(f"{pair}: whole-panel summary differs from the genotype-based control")
        result["pairs"][pair] = {"n1": len(idx1), "n2": len(idx2), "sites": len(coords), "mean": mean,
                                 "weighted": weighted, "comparisons": outcomes}
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, subprocess.CalledProcessError, ValueError) as error:
        print(f"FAILED: {error}. Check the study paths and the .console file in the output directory.", file=sys.stderr)
        sys.exit(2)
