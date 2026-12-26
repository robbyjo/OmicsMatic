#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify Rerio model acquisition against the Oxford Nanopore P110 package, without calling Guppy."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

MODEL = "res_dna_r941_min_modbases-all-context_v001"
ARCHIVE = "726c04e0c97ecddb3f57db2fb419e07c986ce0b872120effb5a94726b5120887"


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(args):
    if not args.research_use or not args.archive.is_file():
        print("SKIP3. Supply the official --archive and confirm --research-use only for permitted "
              "internal research with Oxford Nanopore data.", file=sys.stderr)
        return 3
    archive = args.archive.resolve()
    check(sha(archive) == ARCHIVE, "Wrong archive. Check the P110 model release.")
    expected = []
    with tarfile.open(archive, "r:gz") as package:
        for member in package:
            check(member.isfile(), "Expected regular files")
            with package.extractfile(member) as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
            expected.append(dict(filename=member.name, bytes=str(member.size), sha256=digest))
    check([x["filename"] for x in expected] == [MODEL+".cfg", MODEL+".jsn"], "Unexpected layout")
    root = args.work.resolve()
    root.mkdir(mode=0o700, parents=True)
    jar = args.jar.resolve(strict=True)
    runs = {}

    def run(name, status, *options):
        out = root/name
        cmd = [args.java, "-jar", jar, "rerio", "--no-config", "--out", out, *options]
        result = subprocess.run(cmd, cwd=root, capture_output=True)
        if result.returncode == 3 and status == 0:
            print("SKIP3. Check the prerequisites in", out/"WARNINGS.md", file=sys.stderr)
            sys.exit(3)
        check(result.returncode == status, f"{name} exited {result.returncode}. Inspect {out}")
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"] == status, name)
        warning = (out/"WARNINGS.md").read_text(encoding="utf8")
        target = out/"basecall_models"
        receipt = out/"model.tsv"
        runs[name] = status
        if status:
            check(("FAIL2" if status == 2 else "SKIP3") in warning, name)
            check(not receipt.exists() and not target.exists(), "Results from failed admission")
            return
        check("MODEL ONLY" in warning and "6.5.7" in warning, "Missing Guppy warning")
        with receipt.open(encoding="utf8", newline="") as f:
            check(list(csv.DictReader(f, delimiter="\t")) == expected, "Wrong receipt")
        if "--verify-only" in options:
            check(not target.exists(), "Unexpected installed copy")
            return
        check(sorted(p.name for p in target.iterdir()) == [x["filename"] for x in expected], name)
        for x in expected:
            check(sha(target/x["filename"]) == x["sha256"], "Written file differs")
        return target

    consent = ["--research-use", "true"]
    materialized = run("archive", 0, "--archive", archive, *consent)
    run("check", 0, "--installed", materialized, "--verify-only", "true", *consent)
    run("unconfirmed", 3, "--archive", archive)
    run("missing", 3, "--archive", root/"absent", *consent)
    # A same-size synthetic impostor exercises content validation without editing the software.
    invalid = root/"invalid.tgz"
    with invalid.open("xb") as f:
        f.truncate(archive.stat().st_size)
    run("invalid", 2, "--archive", invalid, *consent)
    wrong = root/"wrong"
    wrong.mkdir()
    for x in expected:
        with (wrong/x["filename"]).open("xb") as f:
            f.truncate(int(x["bytes"]))
    run("wrong_files", 2, "--installed", wrong, *consent)
    if args.check_download:
        run("publisher", 0, "--download", "true", "--verify-only", "true", *consent)
    check(sha(archive) == ARCHIVE, "Archive changed during testing")
    report = dict(status="PASS", model=MODEL, archive_sha256=ARCHIVE, members=expected,
                  receipt_sha256=sha(root/"archive/model.tsv"), cases=runs, guppy_executed=False,
                  jar=sha(jar), verifier=sha(Path(__file__)))
    (root/"verification.json").write_text(json.dumps(report, indent=2)+"\n", encoding="ascii")
    print("Verified model files. Keep the private work directory out of source control. No Guppy run.")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "archive", "work"):
        parser.add_argument("--"+key, required=True, type=Path)
    parser.add_argument("--research-use", action="store_true")
    parser.add_argument("--check-download", action="store_true")
    try:
        sys.exit(verify(parser.parse_args()))
    except (OSError, ValueError, tarfile.TarError) as e:
        print("FAIL2.", e, "Correct the inputs and select a new private --work folder.", file=sys.stderr)
        sys.exit(2)
