"""Repeat source and packaged donor fits, separating clustering from fixed-likelihood doublet calls."""
import argparse
from pathlib import Path
import subprocess


def execute(args, log, output=None):
    with log.open("xb") as stream:
        if output:
            with output.open("xb") as table:
                subprocess.run(args, check=True, stdout=table, stderr=stream)
        else:
            subprocess.run(args, check=True, stdout=stream, stderr=subprocess.STDOUT)


def cluster(binaries, counts, k, dest, minimum=10):
    dest.mkdir()
    execute([binaries / "souporcell", "--ref_matrix", counts / "ref.mtx", "--alt_matrix", counts / "alt.mtx",
             "--barcodes", counts / "barcodes.tsv", "--num_clusters", str(k), "--min_ref", str(minimum), "--min_alt", str(minimum),
             "--threads", "1", "--restarts", "100", "--seed", "117"],
            dest / "souporcell.log", dest / "clusters_tmp.tsv")
    troublet(binaries, counts, dest / "clusters_tmp.tsv", dest / "clusters.tsv", dest / "troublet.log")


def troublet(binaries, counts, fit, dest, log):
    execute([binaries / "troublet", "--refs", counts / "ref.mtx", "--alts", counts / "alt.mtx", "--clusters", fit],
            log, dest)


def packaged(jar, counts, k, dest, minimum=10, binaries=None):
    runtime = ["--bin-dir", binaries] if binaries is not None else []
    execute(["java", "-jar", jar, "souporcell", "assign", "--ref", counts / "ref.mtx", "--alt", counts / "alt.mtx",
             "--barcodes", counts / "barcodes.tsv", "--donors", str(k), "--threads", "1", "--restarts", "100",
             "--min-ref", str(minimum), "--min-alt", str(minimum), "--seed", "117", "--out", dest, *runtime],
            dest.with_suffix(".log"))


def repeats(jar, binaries, counts, k, fixed_fit, dest, n):
    dest.mkdir()
    for i in range(1, n+1):
        cluster(binaries, counts, k, dest / f"direct-{i}")
        packaged(jar, counts, k, dest / f"packaged-{i}", binaries=binaries)
        troublet(binaries, counts, fixed_fit, dest / f"fixed-{i}.tsv", dest / f"fixed-{i}.log")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar", type=Path)
    p.add_argument("binaries", type=Path)
    p.add_argument("counts", type=Path)
    p.add_argument("donors", type=int)
    p.add_argument("fixed_original_clustering", type=Path)
    p.add_argument("new_output", type=Path)
    p.add_argument("--repeats", type=int, default=4)
    a = p.parse_args()
    repeats(a.jar, a.binaries, a.counts, a.donors, a.fixed_original_clustering, a.new_output, a.repeats)
