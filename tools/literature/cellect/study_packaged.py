"""Run packaged CELLECT across all autosomes and prioritize one P192 cohort against Pulit WHRadjBMI."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import os
import subprocess

from study_gwas import digest


def run(jar, sha256, specificity, reference, sumstats, out, jobs, reuse_blocks=None):
    if digest(jar) != sha256:
        raise ValueError("Packaged JAR digest differs")
    out.mkdir(parents=True, exist_ok=False)
    blocks = reuse_blocks or out/"blocks"
    if reuse_blocks is None:
        blocks.mkdir()
    base = ["java", "-Xmx512m", "-jar", str(jar.resolve()), "cellect"]
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")

    def chromosome(chrom):
        dst = blocks/f"chr{chrom}"
        cmd = base + ["ld-scores", "--specificity", str(specificity.resolve()), "--reference",
                      str(reference.resolve()), "--chrom", str(chrom), "--threads", "1",
                      "--timeout-seconds", "10800", "--out", str(dst.resolve())]
        with (out/f"ld-{chrom}.log").open("xb") as f:
            subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)

    if reuse_blocks is None:
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            list(pool.map(chromosome, range(22, 0, -1)))
    else:
        for chrom in range(1, 23):
            run_metadata = blocks/f"chr{chrom}"/"results/run.json"
            if not run_metadata.is_file():
                raise ValueError("Incomplete chromosome: " + str(chrom))
    cmd = base + ["prioritize", "--ld-scores", str(blocks.resolve()),
                  "--sumstats", str(sumstats.resolve()), "--reference", str(reference.resolve()),
                  "--out", str((out/"prioritization").resolve()), "--timeout-seconds", "10800"]
    with (out/"prioritize.log").open("xb") as f:
        subprocess.run(cmd, env=env, stdout=f, stderr=subprocess.STDOUT, check=True)
    if digest(jar) != sha256:
        raise ValueError("JAR changed during analysis")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "specificity", "reference", "sumstats", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--sha256", required=True)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--reuse-blocks", type=Path, help="Validate and prioritize completed chromosome packages")
    run(**vars(p.parse_args()))
