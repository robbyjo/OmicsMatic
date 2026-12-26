#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the P054 medaka TensorFlow package without extracting or deserializing the model."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

MODEL = "r941_min_sup_g507_model.tar.gz"
ARCHIVE = "96081dae2448b72f3a1d37e4842704f8bf13d0b1b64bc179985f8c729a46d4f7"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(args):
    if not args.archive.is_file():
        print("SKIP3. Supply --archive with the original medaka TensorFlow model package.", file=sys.stderr)
        return 3
    archive = args.archive.resolve()
    check(sha(archive) == ARCHIVE, "Wrong archive. Check the P054 model release.")
    expected = []
    with tarfile.open(archive, "r:gz") as package:
        for member in package:
            if member.isdir():
                continue
            check(member.isfile(), "Expected regular files")
            with package.extractfile(member) as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            expected.append(dict(filename=member.name, bytes=str(member.size), sha256=digest))
    check(len(expected) == 5, "Expected five model files")
    root = args.work.resolve()
    root.mkdir(mode=0o700, parents=True)
    jar = args.jar.resolve(strict=True)
    runs = {}

    def run(name, status, *options):
        out = root/name
        cmd = [args.java, "-jar", jar, "medaka", "--no-config", "--out", out, *options]
        result = subprocess.run(cmd, cwd=root, capture_output=True)
        if result.returncode == 3 and status == 0:
            print("SKIP3. Check the prerequisites in", out/"WARNINGS.md", file=sys.stderr)
            sys.exit(3)
        check(result.returncode == status, f"{name} exited {result.returncode}. Inspect {out}")
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"] == status, name)
        warning = (out/"WARNINGS.md").read_text(encoding="utf8")
        target = out/"models"
        receipt = out/"model.tsv"
        runs[name] = status
        if status:
            check(("FAIL2" if status == 2 else "SKIP3") in warning, name)
            check(not receipt.exists() and not target.exists(), "Results from failed admission")
            return
        check("MODEL ONLY" in warning and "longread_umi" in warning and "unknown" in warning,
              "Missing P054 study limitation")
        with receipt.open(encoding="utf8", newline="") as f:
            check(list(csv.DictReader(f, delimiter="\t")) == expected, "Wrong receipt")
        if "--verify-only" in options:
            check(not target.exists(), "Unexpected installed copy")
            return
        check([p.name for p in target.iterdir()] == [MODEL], name)
        check(sha(target/MODEL) == ARCHIVE, "Written package differs")
        return target

    materialized = run("archive", 0, "--archive", archive)
    run("check", 0, "--installed", materialized, "--verify-only", "true")
    run("conflict", 2, "--archive", archive, "--download", "true")
    run("missing", 3, "--archive", root/"absent")
    # A same-size synthetic impostor exercises content validation without editing the software.
    invalid = root/"invalid.tgz"
    with invalid.open("xb") as f:
        f.truncate(archive.stat().st_size)
    run("invalid", 2, "--archive", invalid)
    wrong = root/"wrong"
    wrong.mkdir()
    (wrong/MODEL).write_bytes(invalid.read_bytes())
    run("wrong_files", 2, "--installed", wrong)
    if args.check_download:
        run("publisher", 0, "--download", "true", "--verify-only", "true")
    check(sha(archive) == ARCHIVE, "Archive changed during testing")
    report = dict(status="PASS", model=MODEL, archive_sha256=ARCHIVE, members=expected,
                  receipt_sha256=sha(root/"archive/model.tsv"), cases=runs, consensus_executed=False,
                  jar=sha(jar), verifier=sha(Path(__file__)))
    (root/"verification.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    print("Verified model files. Keep the private work directory out of source control. No consensus run.")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "archive", "work"):
        parser.add_argument("--"+key, required=True, type=Path)
    parser.add_argument("--check-download", action="store_true")
    try:
        sys.exit(verify(parser.parse_args()))
    except (OSError, ValueError, tarfile.TarError) as e:
        print("FAIL2.", e, "Correct the inputs and select a new private --work folder.", file=sys.stderr)
        sys.exit(2)
