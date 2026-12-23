#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate small, deterministic chromosome X controls and execute pinned REGENIE releases."""

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import random
import subprocess
import sys
import tempfile
from urllib.error import URLError
from urllib.request import urlopen
import zipfile

RELEASES = Path(__file__).resolve().parents[1] / "regenie_qt/releases.json"
POSITIONS = [10250, 2699520, 2699521, 2781479, 2781480, 3290909, 7400321, 9800032,
             14800111, 33300318, 43980525, 82182809, 99999999, 124222222, 130100001,
             154931043, 154931044, 155701382, 155701383, 155888888]


def fixture(folder):
    """Synthetic samples only. Supply fixed, nonzero external predictions for the step-2 check."""
    folder.mkdir()
    rng = random.Random(205192)
    n = 600
    sex = [0 if i % 71 == 0 else 1 + i % 2 for i in range(n)]
    ids = [f"f{i} i{i}" for i in range(n)]
    keys = [x.replace(" ", "_") for x in ids]

    def write(name, lines):
        (folder / name).write_bytes(("\n".join(lines) + "\n").encode())

    write("example.fam", [f"{key} 0 0 {s} -9" for key, s in zip(ids, sex)])
    packed = bytearray(b"\x6c\x1b\x01")
    bim = []
    for j, bp in enumerate([81111, *POSITIONS]):
        chrom = 1 if j == 0 else 23
        bim.append(f"{chrom} r{j} 0 {bp} A G")
        p = [.16, .63, .28, .45, .7, .24, .04][j % 7]
        for i, s in enumerate(sex):
            g = int(rng.random() < p)
            if s == 1 and j > 0 and 2699521 <= bp <= 155701382:
                g *= 2
            else:
                g += int(rng.random() < p)
            if j == 6 and i == 10:
                g = 1  # Retain and warn about this male non-PAR heterozygote.
            if j in (8, 9):
                g = 2 if i in (2, 4, 6, 8) or (j == 9 and i == 10) else 0
            if j == 12:
                g = 1 if i == 10 else 2 if i in (2, 4, 6, 8) else 0
            if j not in (8, 9, 12) and (i * 3 + j) % 37 == 0:
                g = -1
            if i % 4 == 0:
                packed.append(0)
            packed[-1] |= {2: 0, -1: 1, 1: 2, 0: 3}[g] << (2 * (i % 4))
    write("example.bim", bim)
    (folder / "example.bed").write_bytes(packed)
    ph = ["FID IID QT BT"]
    cov = ["FID IID AGE"]
    for i in reversed(range(n)):
        age = 30 + i % 49
        y = rng.random() * 4 + .03 * age + (.3 if sex[i] == 1 else 0)
        b = int(rng.random() < .24 + age / 600)
        ph.append(f"{ids[i]} {y:.8f} {b}")
        cov.append(f"{ids[i]} {age}")
    write("phenotypes.txt", ph)
    write("covar.txt", cov)
    for t in ("QT", "BT"):
        lines = ["FID_IID " + " ".join(reversed(keys))]
        for k in range(1, 24):
            lines.append(str(k) + " " + " ".join(str(rng.randrange(-100, 101) / 500) for _ in keys))
        write(t + ".loco", lines)
        write(t + ".list", [f"{t} {t}.loco"])


def cases(version):
    for trait in ("QT", "BT"):
        for stratum in ("combined", "male", "female"):
            yield dict(name=trait + "-" + stratum, trait=trait, stratum=stratum, build="b38",
                       order="last", mac=5, skip=False, correction="none")
        yield dict(name=trait + "-reverse", trait=trait, stratum="combined", build="b37",
                   order="first", mac=1, skip=False, correction="none")
        if version == "4.1.3":
            for order in ("first", "last"):
                yield dict(name=trait + "-uncompensated-" + order, trait=trait, stratum="combined",
                           build="b38", order=order, mac=1, skip=True, correction="none")
    if version == "4.1.3":
        for correction in ("firth", "firth-approx"):
            yield dict(name="BT-" + correction, trait="BT", stratum="combined", build="b38",
                       order="last", mac=5, skip=False, correction=correction)


def commands(version, case):
    t = case["trait"]
    flags = ["--step", "2", "--bed", "example", "--" + t.lower(), "--phenoFile", "phenotypes.txt",
             "--phenoColList", t, "--covarFile", "covar.txt", "--covarColList", "AGE",
             "--bsize", "10", "--threads", "1", "--pred", t + ".list",
             "--minMAC", str(case["mac"]), "--out", case["name"]]
    if version == "4.1.3":
        flags.extend(["--seed", "17"])
    if version not in ("2.2.4", "3.1.1"):
        flags.extend(["--par-region", "hg19" if case["build"] == "b37" else "hg38"])
    if case["stratum"] != "combined":
        flags.extend(["--sex-specific", case["stratum"]])
    if case["order"] == "first":
        flags.append("--ref-first")
    if case["skip"]:
        flags.append("--skip-dosage-comp")
    if case["correction"] != "none":
        flags.extend(["--firth", "--pThresh", "0.5"])
        if case["correction"] == "firth-approx":
            flags.append("--approx")
    return flags


def sha(data):
    return hashlib.sha256(data).hexdigest()


def upstream(out, version, pin):
    with tempfile.TemporaryDirectory(prefix="regenie-x-") as tmp:
        directory = Path(tmp)
        with urlopen(pin["url"], timeout=60) as f:
            archive = f.read(pin["bytes"] + 1)
        if len(archive) != pin["bytes"] or sha(archive) != pin["sha256"]:
            raise ValueError(f"Changed archive for {version}")
        with zipfile.ZipFile(io.BytesIO(archive)) as source:
            exe = source.read(pin["member"])
        if sha(exe) != pin["executable_sha256"]:
            raise ValueError(f"Changed binary for {version}")
        engine = directory / "regenie"
        engine.write_bytes(exe)
        engine.chmod(0o700)
        work = directory / "data"
        fixture(work)
        dest = out / version
        dest.mkdir()
        env = dict(os.environ, OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                   TMPDIR=tmp, HOME=tmp)
        record = dict(version=version, sha256=pin["executable_sha256"],
                      inputs={f.name: sha(f.read_bytes()) for f in sorted(work.iterdir())}, runs={})
        for case in cases(version):
            args = commands(version, case)
            proc = subprocess.run([engine, *args], cwd=work, env=env, capture_output=True, timeout=60)
            log = (proc.stdout + proc.stderr).decode(errors="replace")
            if proc.returncode:
                raise RuntimeError(f'{version} {args} {log[-1350:]}')
            body = (work / (case["name"] + "_" + case["trait"] + ".regenie")).read_bytes()
            (dest / (case["name"] + ".regenie")).write_bytes(body)
            record["runs"][case["name"]] = dict(argv=args, sha256=sha(body),
                    male_warning="genotype is 1 for a male" in log)
        (dest / "provenance.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--allow-download", action="store_true")
    args = parser.parse_args()
    if not args.allow_download or platform.system() != "Linux" or platform.machine() != "x86_64":
        print("SKIP3. Use a permitted Linux x86-64 host and --allow-download for the reference only.",
              file=sys.stderr)
        return 3
    try:
        args.out.mkdir()
        for version, pin in json.loads(RELEASES.read_bytes()).items():
            upstream(args.out, version, pin["linux"])
    except (PermissionError, FileNotFoundError, URLError, ConnectionError, TimeoutError) as e:
        print("SKIP3.", e, "Check permitted download and runtime access.", file=sys.stderr)
        return 3
    except Exception as e:
        print("FAIL2.", e, "Check the selected runtime and controls. Retry in a new directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
