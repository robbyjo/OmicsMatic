"""Run a packaged BridgePRS adapter against the original two-population example."""
import argparse
import csv
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--runtime", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--trait", choices=["continuous", "binary"], required=True)
    parser.add_argument("--release", choices=["0.1", "2023-11-13"], default="0.1")
    args = parser.parse_args()
    data, runtime, out = args.data.resolve(), args.runtime.resolve(), args.out.resolve()
    out.parent.mkdir(exist_ok=True, parents=True)
    manifest = out.with_suffix(".populations.tsv")
    with manifest.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow("population sumstats qc_snplist bfile ld_bfile ld_ids test_data valid_data".split())
        for pop in ("eur", "afr"):
            writer.writerow([pop.upper(), data / "sumstats" / (pop + ".chr"),
                data / "sumstats" / "qc_snplist3.txt", data / "bfiles" / "chr",
                data / "bfiles" / "chr", data / (pop + "_ids.txt"), data / (pop + "_test.dat"),
                data / "afr_valid.dat" if pop == "afr" else ""])
    command = ["java", "-jar", str(args.jar.resolve()), "bridgeprs", "run",
        "--release", args.release, "--runtime-dir", str(runtime), "--populations", str(manifest),
        "--phenotype", "y" if args.trait == "continuous" else "y.binary",
        "--trait", args.trait, "--fst", "0.15", "--cores", "2", "--seed", "25176",
        "--strand-check", "true", "--summary-suffix", ".glm.linear.gz", "--plink",
        str(runtime / "bin/plink"), "--rscript", "/usr/bin/Rscript", "--r-library",
        str(runtime / "Rlib"), "--out", str(out)]
    subprocess.run(command, check=True)


if __name__ == "__main__":
    main()
