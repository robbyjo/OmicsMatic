#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both dual ridge systems and uneven fold boundaries on a masked example."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from reference import RELEASES, mask_calls, sha

VERSION = "4.1.3"
CASES = {"wide_block": 401, "wide_stack": 5}
N = 337
FOLDS = 7


def panel(fixtures, root):
    pins = json.loads((fixtures / "provenance.json").read_bytes())["files"]
    for name in ("example_3chr.bed", "example_3chr.bim", "example_3chr.fam", "phenotype.txt", "covariates.txt"):
        data = (fixtures / name).read_bytes()
        if sha(data) != pins[name]:
            raise ValueError("Unexpected example file " + name)
    (root / "subset.bim").write_bytes((fixtures / "example_3chr.bim").read_bytes())
    fam = (fixtures / "example_3chr.fam").read_bytes().splitlines()[:N]
    (root / "subset.fam").write_bytes(b"\n".join(fam) + b"\n")
    masked = mask_calls((fixtures / "example_3chr.bed").read_bytes())
    bed = bytearray(masked[:3])
    for offset in range(3, len(masked), 125):
        bed.extend(masked[offset:offset + (N+3)//4])
        bed[-1] &= 3  # N = 337, a single call occupies the last byte
    (root / "subset.bed").write_bytes(bed)
    return {"_".join(line.decode("ascii").split()[:2]) for line in fam}


def original(exe, fixtures, dest):
    binary = RELEASES[VERSION]["linux"]["executable_sha256"]
    if sha(exe.read_bytes()) != binary:
        raise ValueError("Supply the pinned REGENIE 4.1.3 Linux executable")
    with tempfile.TemporaryDirectory(prefix="ridge-wide-") as folder:
        root = Path(folder)
        panel(fixtures, root)
        env = dict(os.environ, TMPDIR=folder, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        dest.mkdir()
        for name, size in CASES.items():
            command = [exe, "--step", "1", "--bed", "subset", "--phenoFile", fixtures / "phenotype.txt",
                       "--phenoColList", "Y1", "--covarFile", fixtures / "covariates.txt",
                       "--covarColList", "V1,V2,V3", "--bsize", str(size), "--threads", "1", "--cv",
                       str(FOLDS), "--ref-first", "--seed", "17", "--out", name]
            run = subprocess.run(command, cwd=root, env=env, capture_output=True, timeout=120)
            if run.returncode:
                raise ValueError((run.stdout + run.stderr).decode(errors="replace")[-1200:])
            source = (root / (name + "_pred.list")).read_text().split()
            if len(source) != 2 or source[0] != "Y1":
                raise ValueError("Unexpected trait predictions")
            shutil.copyfile(root / Path(source[1]).name, dest / (name + ".loco"))


def replay(args):
    from fit_verify import compare_loco, invoke
    cases = {}
    with tempfile.TemporaryDirectory(prefix="java-ridge-wide-") as folder:
        root = Path(folder)
        roster = panel(args.fixtures, root)
        if len(roster) != N:
            raise ValueError("Unexpected roster")
        for name, size in CASES.items():
            fit = root / name
            invoke(args, fit, "qt-fit-java", root / "subset", "first",
                   "--phenotypes", args.fixtures / "phenotype.txt", "--covariates", args.fixtures / "covariates.txt",
                   "--covariate-columns", "V1,V2,V3", "--block-size", str(size), "--folds", str(FOLDS))
            cases[name] = compare_loco(args.reference / (name + ".loco"), fit / "predictions/p0.loco", roster)
            cases[name]["block_size"] = size
        return dict(synthetic=True, version=VERSION, folds=FOLDS, cases=cases,
                    jar_sha256=sha(args.jar.read_bytes()), verifier_sha256=sha(Path(__file__).read_bytes()),
                    masked_bed_sha256=sha((root / "subset.bed").read_bytes()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixtures", type=Path)
    parser.add_argument("--original", type=Path)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    args.fixtures = (args.fixtures or Path(__file__).resolve().parents[3] / "src/test/resources/regenie").resolve()
    if args.original:
        original(args.original.resolve(strict=True), args.fixtures, args.reference)
        return
    if not args.jar or not args.report or args.report.exists():
        parser.error("Supply --jar and a new --report path for the comparison")
    args.jar = args.jar.resolve(strict=True)
    result = replay(args)
    with args.report.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print(result["cases"])


if __name__ == "__main__":
    main()
