#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare binary ridge fitting immediately below and at the 5,000-sample fold boundary."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True

HERE = Path(__file__).resolve().parent
RELEASES = HERE / "releases.json"
if not RELEASES.is_file():
    RELEASES = HERE.parent / "regenie_qt" / "releases.json"
VERSION = "4.1.3"
CASES = {"n4999": 4999, "n5000": 5000}
BLOCK_SIZE = 5
FOLDS = 7
MARKERS = 24


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def binary_hash():
    return json.loads(RELEASES.read_bytes())[VERSION]["linux"]["executable_sha256"]


def panel(root, n):
    """Generate nested cohorts with identical leading samples on every platform."""
    fam, bim, keys = [], [], []
    phenotype = ["FID\tIID\tY1"]
    covariate = ["FID\tIID\tV1"]
    stride = (n + 3) // 4
    bed = bytearray(b"\x6c\x1b\x01") + bytearray(MARKERS * stride)
    for j in range(MARKERS):
        bim.append(f"{1 + j // 8}\trs{j + 1}\t0\t{1000 + j}\tA\tC")
    missing = cases = 0
    for i in range(n):
        fid, iid = f"F{i + 1:04d}", f"I{i + 1:04d}"
        keys.append(fid + "_" + iid)
        fam.append(f"{fid}\t{iid}\t0\t0\t{1 + i % 2}\t-9")
        # Integer draws keep both the calls and the outcomes independent of floating-point libraries.
        draws = hashlib.shake_256(f"omicsmatic/bt/v1/{i}".encode("ascii")).digest(3 * MARKERS + 2)
        dosage = []
        for j in range(MARKERS):
            p = 48 + (17 * j) % 72
            copies = int(draws[3 * j] < p) + int(draws[3 * j + 1] < p)
            dosage.append(copies)
            absent = draws[3 * j + 2] < 3
            missing += int(absent)
            code = 1 if absent else (0, 2, 3)[copies]
            bed[3 + j * stride + i // 4] |= code << (2 * (i % 4))
        # One independent signal per autosome. Masked calls retain their latent phenotype effect.
        v = draws[-2] % 9 - 4
        threshold = 128 + 6 * v + 28 * (dosage[0] - 1) - 23 * (dosage[10] - 1) + 21 * (dosage[20] - 1)
        case = int(draws[-1] < threshold)
        cases += case
        phenotype.append(f"{fid}\t{iid}\t{1 + case}")
        covariate.append(f"{fid}\t{iid}\t{v}")
    paths = {"panel.bed": bed}
    for name, lines in (("panel.bim", bim), ("panel.fam", fam), ("phenotype.txt", phenotype),
                        ("covariates.txt", covariate)):
        paths[name] = ("\n".join(lines) + "\n").encode("ascii")
    for name, data in paths.items():
        (root / name).write_bytes(data)
    if not (len(set(keys)) == n and 0 < cases < n and 0 < missing < n * MARKERS):
        raise ValueError("Review the synthetic sample roster, missing calls and case distribution")
    return keys, dict(input_sha256={k: digest(root / k) for k in paths},
                      missing_calls=missing, case_count=cases, control_count=n - cases)


def original(exe, fixtures, dest):
    """Generate only the two Linux controls. The shared driver passes an unused fixtures argument."""
    exe = Path(exe).resolve(strict=True)
    if digest(exe) != binary_hash():
        raise ValueError("Supply the pinned REGENIE 4.1.3 Linux executable")
    dest = Path(dest)
    dest.mkdir()
    with tempfile.TemporaryDirectory(prefix="bt-boundary-") as folder:
        env = dict(os.environ, TMPDIR=folder, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        for name, n in CASES.items():
            root = Path(folder).resolve() / name
            root.mkdir()
            panel(root, n)
            command = [str(exe), "--step", "1", "--bed", "panel", "--ref-first", "--bt", "--cc12",
                       "--phenoFile", "phenotype.txt", "--phenoColList", "Y1", "--covarFile", "covariates.txt",
                       "--covarColList", "V1", "--bsize", str(BLOCK_SIZE), "--cv", str(FOLDS),
                       "--threads", "1", "--seed", "17", "--out", name]
            run = subprocess.run(command, cwd=root, env=env, capture_output=True, timeout=240)
            if run.returncode:
                log = (run.stdout + run.stderr).decode(errors="replace")
                raise ValueError(f"{name} REGENIE exit {run.returncode}. {log[-1200:]}")
            source = (root / (name + "_pred.list")).read_text().split()
            if len(source) != 2 or source[0] != "Y1":
                raise ValueError(f"{name} expected a single Y1 LOCO file in the prediction list")
            shutil.copyfile(root / Path(source[1]).name, dest / (name + ".loco"))


def check_fit(fit, n):
    model = json.loads((fit / "regenie-model.json").read_bytes())
    expected = n if n < 5000 else FOLDS
    if model["folds"] != expected:
        raise ValueError(f"{fit.parent.name} expected {expected} folds, got {model['folds']}")
    with (fit / "cv.tsv").open(encoding="utf-8", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        if table.fieldnames != ["h2", "penalty", "mean_nll", "selected"]:
            raise ValueError("Check the binary cv.tsv column names")
        rows = list(table)
    selected = []
    for row in rows:
        h2, penalty, loss = (float(row[k]) for k in ("h2", "penalty", "mean_nll"))
        if not (0 < h2 < 1 and math.isfinite(penalty) and penalty > 0 and math.isfinite(loss)
                and loss >= 0 and row["selected"] in ("true", "false")):
            raise ValueError(f"{fit.parent.name} invalid binary cross-validation row {row}")
        if row["selected"] == "true":
            selected.append((h2, loss))
    if len(rows) != 5 or len(selected) != 1 or selected[0][1] != min(float(r["mean_nll"]) for r in rows):
        raise ValueError(f"{fit.parent.name} expected a single minimum-loss selection among five penalties")
    h2, loss = selected[0]
    if h2 != model["selected_h2"]:
        raise ValueError(f"{fit.parent.name} cv.tsv disagrees with the model's selected_h2")
    return dict(folds=model["folds"], selected_h2=h2, mean_nll=loss, cv_sha256=digest(fit / "cv.tsv"))


def replay(args):
    # Keep the Linux control generator independent of the Java comparison helpers.
    from fit_verify import compare_loco, invoke, read_loco
    files = dict(jar=args.jar, verifier=Path(__file__), releases=RELEASES, comparator=HERE / "fit_verify.py",
                 reference=HERE / "reference.py", score_verifier=HERE / "verify.py")
    hashes = {key + "_sha256": digest(path) for key, path in files.items()}
    controls = {name: args.reference / (name + ".loco") for name in CASES}
    originals = {path: digest(path) for path in controls.values()}
    cases = {}
    with tempfile.TemporaryDirectory(prefix="java-bt-boundary-") as folder:
        for name, n in CASES.items():
            root = Path(folder).resolve() / name
            root.mkdir()
            keys, stats = panel(root, n)
            fit = root / "fit"
            invoke(args, fit, "bt-fit-java", root / "panel", "first", "--binary-coding", "1/2",
                   "--phenotypes", root / "phenotype.txt", "--covariates", root / "covariates.txt",
                   "--covariate-columns", "V1", "--block-size", str(BLOCK_SIZE), "--folds", str(FOLDS))
            output = fit / "predictions/p0.loco"
            try:
                stats.update(check_fit(fit, n))
                roster = set(keys)
                actual = read_loco(output, roster)
                stats.update(compare_loco(controls[name], roster, actual, digest(output)))
            except (KeyError, ValueError) as exc:
                raise ValueError(f"{name} binary fit. {exc}") from exc
            if any(digest(root / k) != v for k, v in stats["input_sha256"].items()):
                raise ValueError(f"{name} synthetic inputs changed during fitting")
            cases[name] = stats
    if any(digest(path) != hashes[key + "_sha256"] for key, path in files.items()) or any(
            digest(path) != value for path, value in originals.items()):
        raise ValueError("JAR, verification scripts, release pins or LOCO controls changed during validation")
    return dict(**hashes, synthetic=True, version=VERSION, executable_sha256=binary_hash(),
                markers=MARKERS, block_size=BLOCK_SIZE, requested_folds=FOLDS, binary_coding="1/2",
                allele_order="first", reference_significant_digits=6, cases=cases,
                total_predictions=sum(v["cells"] for v in cases.values()),
                max_abs_error=max(v["max_abs_error"] for v in cases.values()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, help="Use the pinned Linux executable to generate controls")
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    if args.original:
        original(args.original, None, args.reference)
        return
    if not args.jar or not args.report or args.report.exists() or not args.report.parent.is_dir():
        parser.error("Supply --jar and a new --report file in an existing directory")
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError(f"Missing Java executable {args.java}")
    args.java = Path(java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.reference = args.reference.resolve(strict=True)
    report = replay(args)
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(f"Verified {report['total_predictions']} LOCO values from the 4,999- and 5,000-sample binary fits.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as failure:
        print(f"SKIP3. {failure}. Check permissions, the pinned executable for control generation, "
              "or Java, JAR and both .loco files for replay.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, TypeError, csv.Error, ArithmeticError, subprocess.TimeoutExpired) as failure:
        print(f"FAIL2. {failure}. Review the indicated inputs and rerun with a fresh destination.", file=sys.stderr)
        sys.exit(2)
