"""Time a packaged CELLEX engine on all full P192 cohorts and compare it to original CELLEX output."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

from p192_compare import compare
from p192_sources import COHORTS


def jar_digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            sha.update(block)
    return sha.hexdigest()


def run(args):
    if jar_digest(args.jar) != args.jar_sha256:
        raise ValueError("Packaged JAR differs from the supplied SHA-256")
    args.new_output.mkdir()
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    summary = {"engine": args.engine, "jar_sha256": args.jar_sha256, "cohorts": {}}
    for cohort, series in COHORTS.items():
        directory = args.new_output / cohort
        base = ["java", "-XX:ActiveProcessorCount=1", "-Xmx8g", "-jar", str(args.jar), "cellex"]
        inputs = ["--counts", str(args.originals / f"{series}_matrix.mtx.gz"), "--genes", str(args.prepared / cohort / "genes.tsv"),
                  "--cells", str(args.prepared / cohort / "cells.tsv"), "--python", str(args.python)]
        if args.engine == "prepare-score":
            saved = args.new_output / f"{cohort}-summaries"
            commands = [base + ["prepare"] + inputs + ["--out", str(saved)],
                        base + ["score", "--summaries", str(saved), "--out", str(directory)]]
        else:
            flags = [] if args.engine == "default" else ["--engine", args.engine]
            commands = [base + ["specificity"] + flags + inputs + ["--out", str(directory)]]
        started = time.monotonic()
        with (args.new_output / f"{cohort}.log").open("x", encoding="utf-8") as f:
            for command in commands:
                result = subprocess.run(command, stdout=f, stderr=subprocess.STDOUT, env=env)
                if result.returncode:
                    raise RuntimeError(f"{cohort}: CELLEX exited {result.returncode}; inspect {cohort}.log")
        elapsed = time.monotonic() - started
        if result.returncode:
            raise RuntimeError(f"{cohort}: CELLEX exited {result.returncode}; inspect {cohort}.log")
        outcome = compare(args.direct / cohort, directory, rtol=5e-7, atol=1e-8)
        outcome.update(command_elapsed_seconds=round(elapsed, 2))
        summary["cohorts"][cohort] = outcome
        (args.new_output / f"{cohort}-agreement.json").write_text(json.dumps(outcome, indent=2) + "\n", encoding="utf-8")
    if jar_digest(args.jar) != args.jar_sha256:
        raise ValueError("Packaged JAR changed during qualification")
    (args.new_output / "agreement.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "originals", "prepared", "direct", "new_output"):
        p.add_argument(name, type=Path)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--engine", choices=("default", "hybrid", "original", "prepare-score"), default="default")
    p.add_argument("--python", type=Path, default=Path(sys.executable))
    run(p.parse_args())
