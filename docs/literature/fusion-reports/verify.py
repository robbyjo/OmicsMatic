# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline R006 study and EnFusion reference comparison on existing reports."""

import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

BOOK = "41588_2024_1929_MOESM4_ESM.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/" + BOOK
BOOK_SHA = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"


def module(name):
    spec = importlib.util.spec_from_file_location(name, Path(__file__).with_name(name + ".py"))
    obj = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(obj)
    return obj


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "jar", "java", "rscript", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    controls = module("controls")
    data = module("study")
    pins = {**controls.PINS, BOOK: (URL, BOOK_SHA)}
    inputs = {}
    for name, (url, expected) in pins.items():
        if digest(args.source/name) != expected:
            raise ValueError("Restore the exact source file for " + name)
        inputs[name] = {"url": url, "sha256": expected}
    result = {"jar_sha256": digest(args.jar), "upstream": inputs}
    with TemporaryDirectory() as scratch:
        root = Path(scratch)
        audit = root/"study"
        calls = root/"reference"
        audit.mkdir()
        calls.mkdir()
        statuses = []

        def run(op, path):
            target = root/("test"+str(len(statuses)))
            subprocess.run([args.java, "-jar", args.jar, "fusion-reports", op, "--input", path,
                            "--out", target, "--no-config", "--no-log"], check=True, timeout=120)
            state = json.loads((target/"analysis-status.json").read_text(encoding="utf8"))
            if state["status"] != "completed-with-warnings" or state["exit_code"] != 0:
                raise ValueError("Expected an explicit scope warning for " + op)
            if "WARNING" not in (target/"WARNINGS.md").read_text(encoding="utf8"):
                raise ValueError("Missing limitations for " + op)
            statuses.append(op)
            return target

        result["study"] = data.study((args.source/BOOK).read_bytes(), audit, run)
        result["reference"] = controls.controls(args.source, calls, args.rscript, run)
        result["completed_with_warnings"] = statuses
    if digest(args.jar) != result["jar_sha256"]:
        raise ValueError("Package changed during comparison")
    for name, (_, expected) in pins.items():
        if digest(args.source/name) != expected:
            raise ValueError("Input changed during comparison " + name)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions to run this verification")
    main()
