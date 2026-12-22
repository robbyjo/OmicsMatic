#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate case-control associations with original REGENIE on Linux x86-64."""

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from urllib.error import URLError
from urllib.request import urlopen
from zipfile import ZipFile

PIN = "946d7839bdebf28d53e156f07ed339194beefebed9175094675c1f286a5c60aa"
RELEASES = Path(__file__).resolve().parents[1] / "regenie_qt" / "releases.json"
FIXTURES = Path(__file__).resolve().parents[3] / "src/test/resources/regenie"
FILES = ["example_3chr." + ext for ext in ("bed", "bim", "fam")] + ["phenotype_bin.txt", "covariates.txt"]
CASES = {
    "score": ("last", 1, "none", False),
    "first": ("first", 5, "none", False),
    "masked": ("last", 50, "none", False),
    "full": ("last", 1, "firth", False),
    "approx": ("last", 1, "firth-approx", False),
    "p126": ("last", 3, "firth-approx", True),
    "aou": ("last", 5, "firth-approx", True),
    "rare": ("last", 1, "firth-approx", False),
    "back": ("first", 5, "firth-approx", True),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def check_inputs(folder):
    raw = (folder / "provenance.json").read_bytes()
    if sha(raw) != PIN:
        raise ValueError("Restore the original fixture manifest with LF bytes")
    pins = json.loads(raw)["files"]
    for name in FILES:
        if sha((folder / name).read_bytes()) != pins[name]:
            raise ValueError(f"Restore the original fixture {name}")


def mask(folder, dest):
    data = bytearray((folder / "example_3chr.bed").read_bytes())
    for marker in range(500):
        for sample in range(marker % 13, 500, 13):
            i, shift = 3 + 125 * marker + sample // 4, (sample % 4) * 2
            data[i] = (data[i] & ~(3 << shift)) | (1 << shift)
    (dest / "masked.bed").write_bytes(data)
    for ext in (".fam", ".bim"):
        shutil.copyfile(folder / ("example_3chr" + ext), dest / ("masked" + ext))


def run(version, pin, fixtures, dest):
    with tempfile.TemporaryDirectory(prefix="regenie-bt-") as folder:
        d = Path(folder).resolve()
        env = dict(os.environ, TMPDIR=str(d), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
        with urlopen(pin["url"], timeout=90) as stream:
            archive = stream.read(pin["bytes"] + 1)
        if len(archive) != pin["bytes"] or sha(archive) != pin["sha256"]:
            raise ValueError(f"Changed archive for {version}")
        with ZipFile(io.BytesIO(archive)) as z:
            exe = z.read(pin["member"])
        if sha(exe) != pin["executable_sha256"]:
            raise ValueError(f"Changed binary for {version}")
        engine = d / "regenie"
        engine.write_bytes(exe)
        engine.chmod(0o700)
        for name in FILES:
            shutil.copyfile(fixtures / name, d / name)
        mask(fixtures, d)
        output = dest / version
        output.mkdir()
        commands = []

        def invoke(tokens):
            commands.append(tokens)
            proc = subprocess.run([str(engine)] + tokens, env=env, cwd=d, timeout=90,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            if proc.returncode:
                raise RuntimeError(f"{version} {tokens} {proc.stdout.decode(errors='replace')[-600:]}")

        args = ["--bed", "example_3chr", "--bt", "--phenoFile", "phenotype_bin.txt", "--phenoColList", "Y1",
                "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3", "--bsize", "100", "--threads", "1"]
        if version == "4.1.3":
            args.extend(["--seed", "17"])
        invoke(["--step", "1"] + args + ["--cv", "5", "--lowmem", "--lowmem-prefix", "low", "--out", "fit"])
        pred = "fit_pred.list"
        row = (d / pred).read_text().split()
        if len(row) != 2 or row[0] != "Y1":
            raise ValueError("Expected exactly one Y1 prediction file")
        shutil.copyfile(d / Path(row[1]).name, output / "binary.loco")
        for name, (order, mac, correction, back) in CASES.items():
            special = {"rare": "4.1.3", "p126": "2.2.4", "aou": "3.2.5"}
            if special.get(name, version) != version:
                continue
            test = list(args)
            if name == "masked":
                test[1] = "masked"
            test.extend(["--pred", pred, "--minMAC", str(mac)])
            if order == "first":
                test.append("--ref-first")
            if correction != "none":
                test.extend(["--firth", "--pThresh", {"rare": "0.5", "p126": "0.999"}.get(name, "0.05")])
                if correction == "firth-approx":
                    test.append("--approx")
                if back:
                    test.append("--firth-se")
            invoke(["--step", "2"] + test + ["--out", name])
            shutil.copyfile(d / (name + "_Y1.regenie"), output / (name + ".regenie"))
        (output / "commands.json").write_text(json.dumps(commands, indent=2) + "\n")
        record = dict(version=version, executable_sha256=sha(exe), archive_sha256=sha(archive),
                      script_sha256=sha(Path(__file__).read_bytes()), fixtures_sha256=PIN,
                      outputs={p.name: sha(p.read_bytes()) for p in sorted(output.iterdir())})
        (output / "provenance.json").write_text(json.dumps(record, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fixtures", type=Path, default=FIXTURES)
    parser.add_argument("--allow-download", action="store_true")
    args = parser.parse_args()
    if not args.allow_download or not sys.platform.startswith("linux") or os.uname().machine != "x86_64":
        print("SKIP3 Use an approved Linux x86-64 environment and --allow-download.", file=sys.stderr)
        return 3
    try:
        check_inputs(args.fixtures)
        args.out.mkdir()
        for version, profile in json.loads(RELEASES.read_bytes()).items():
            run(version, profile["linux"], args.fixtures, args.out)
    except (FileNotFoundError, PermissionError, URLError, ConnectionError, TimeoutError) as e:
        print("SKIP3", e, "Restore required files and check download and execution access.", file=sys.stderr)
        return 3
    except Exception as e:
        print("FAIL2", e, "Review prerequisites and retry in a new directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
