"""Run five independent ADMIXTURE fits per K on a PLINK panel, preserving seeds and logs."""
import argparse
import concurrent.futures
import os
from pathlib import Path
import re
import subprocess

SEEDS = (18001, 18002, 18003, 18004, 18005)


def fit(executable, panel, outdir, k, seed):
    dest = outdir / f"K{k}-r{seed}"
    dest.mkdir()
    with (dest / "fit.log").open("w") as log:
        result = subprocess.run([str(executable), "-s", str(seed), "-j1", "--cv=5", str(panel), str(k)],
                                cwd=dest, stdout=log, stderr=subprocess.STDOUT)
    text = (dest / "fit.log").read_text()
    if result.returncode or not re.search(r"Converged in [0-9]+ iterations", text):
        raise RuntimeError(f"K{k}, seed {seed}: original ADMIXTURE failed to converge. Review fit.log")
    product = dest / (panel.stem + f".{k}.Q")
    if not product.is_file():
        raise ValueError("ADMIXTURE output Q matrix missing")
    return k, seed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--admixture", type=Path, required=True)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--ks", type=int, nargs="+", default=[2, 3, 4, 5])
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    panel = args.panel.resolve(strict=True)
    args.out.mkdir(parents=True, exist_ok=False)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        tasks = [pool.submit(fit, args.admixture.resolve(strict=True), panel, args.out.resolve(), k, seed)
                 for k in args.ks for seed in SEEDS]
        for future in concurrent.futures.as_completed(tasks):
            k, seed = future.result()
            print(f"Finished K={k} seed={seed}", flush=True)


if __name__ == "__main__":
    main()
