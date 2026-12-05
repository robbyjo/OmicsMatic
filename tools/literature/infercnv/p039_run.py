"""Replay original or packaged inferCNV 1.3.3 on one complete public melanoma RNA assay."""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import subprocess

from p039_melanoma import COHORTS


def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(args):
    work = args.work.resolve(strict=True)
    inputs = work / (args.cohort + "-inputs")
    method = inputs / "input-summary.json"
    info = json.loads(method.read_bytes())
    expected = json.loads((work / "P039-INPUTS.json").read_bytes())["cohorts"][args.cohort]["source_counts"]
    if info != expected or set(info["inputs"]) != {
            "counts.mtx", "cells.txt", "features.txt", "gene-order.tsv", "reference-groups.txt", "annotations.tsv"}:
        raise ValueError("Study count, gene order, group or barcode identities differ")
    for name, fingerprint in info["inputs"].items():
        if (inputs / name).stat().st_size != fingerprint["bytes"] or sha(inputs / name) != fingerprint["sha256"]:
            raise ValueError("Study input changed: " + name)
    r = args.rscript.resolve(strict=True)
    args.out = args.out.resolve()
    scripts = Path(__file__).resolve().parent
    if args.phase == "compare":
        if args.direct is None or args.packaged is None:
            raise ValueError("Supply both completed directories for comparison")
        command = [r, "--vanilla", scripts / "p039_compare.R", args.direct.resolve(strict=True),
                   args.packaged.resolve(strict=True), inputs, args.out]
    elif args.phase == "direct":
        command = [r, "--vanilla", scripts / "p039_infercnv.R", "direct", inputs, args.out,
                   str(args.threads), str(args.seed)]
    else:
        if args.jar is None or not args.jar_sha256:
            raise ValueError("Supply the delivery JAR and independently verified SHA-256")
        jar = args.jar.resolve(strict=True)
        if sha(jar) != args.jar_sha256:
            raise ValueError("Delivery JAR fingerprint differs")
        command = ["java", "-Xmx2g", "-jar", jar, "infercnv", "--edition", "1.3.3", "--format", "mtx",
                   "--counts", inputs / "counts.mtx", "--features", inputs / "features.txt",
                   "--cells", inputs / "cells.txt", "--annotations", inputs / "annotations.tsv",
                   "--gene-order", inputs / "gene-order.tsv", "--reference-groups", inputs / "reference-groups.txt",
                   "--cutoff", "0.1", "--cluster-by-groups", "true", "--denoise", "true", "--hmm", "true",
                   "--no-plot", "true", "--threads", str(args.threads), "--seed", str(args.seed),
                   "--rscript", r, "--out", args.out]
    if args.out.exists():
        raise FileExistsError("Use a new output path: " + str(args.out))
    command = list(map(str, command))
    receipt = args.out.with_name(args.out.name + ".execution.json")
    log = args.out.with_name(args.out.name + ".execution.log")
    details = dict(cohort=args.cohort, phase=args.phase, started=stamp(), command=command,
                   inputs_summary_sha256=sha(method), threads=args.threads, seed=args.seed,
                   rscript_wrapper_sha256=sha(r), jar_sha256=args.jar_sha256,
                   environment_threads={key: os.getenv(key) for key in
                                        ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")})
    with receipt.open("x") as record:
        json.dump(dict(details, status="running"), record, indent=2)
        record.write("\n")
    try:
        with log.open("xb") as trace:
            result = subprocess.run(command, stdout=trace, stderr=subprocess.STDOUT, cwd=work)
        code = result.returncode
    except OSError as failure:
        details["launch_error"] = str(failure)
        code = 2
    details.update(finished=stamp(), status="completed" if code == 0 else "failed", exit_code=code)
    finished = receipt.with_suffix(".completed.tmp")
    with finished.open("x") as record:
        json.dump(details, record, indent=2)
        record.write("\n")
    os.replace(finished, receipt)
    return code


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work", required=True, type=Path)
    p.add_argument("--cohort", required=True, choices=COHORTS)
    p.add_argument("--rscript", required=True, type=Path)
    p.add_argument("--phase", required=True, choices=("direct", "packaged", "compare"))
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--threads", default=4, type=int)
    p.add_argument("--seed", default=3241, type=int)
    p.add_argument("--direct", type=Path)
    p.add_argument("--packaged", type=Path)
    p.add_argument("--jar", type=Path)
    p.add_argument("--jar-sha256")
    args = p.parse_args()
    if args.threads < 1:
        p.error("Specify a positive thread count")
    os.umask(0o077)
    raise SystemExit(run(args))
