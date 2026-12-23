#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Generate dominant and recessive hard-call and probability controls and execute pinned REGENIE releases."""

import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import random
import struct
import subprocess
import sys
import tempfile
from urllib.error import URLError
from urllib.request import urlopen
import zipfile
import zlib

RELEASES = Path(__file__).resolve().parents[1] / "regenie_qt/releases.json"
POSITIONS = [(1, 81111 + 1001 * i) for i in range(8)] + [(2, 30000 + 17 * i) for i in range(4)] + [
    (23, bp) for bp in (10250, 2699520, 2699521, 2781479, 2781480, 3290909, 7400321,
                       9800032, 154931043, 154931044, 155701382, 155701383)
]


ALLELES = [("A", "G"), ("C", "T"), ("G", "C"), ("AT", "A")]


def calls(j, sex):
    """Return counts of the first allele before introducing missingness."""
    if 2 <= j <= 7:
        # The first two female homozygotes have different binary outcomes.
        homs = (1, 3, 7)[:1 + (j - 2) % 3]
        for i in range(len(sex)):
            g = 2 if i in homs else int(20 <= i < 40)
            yield 2 - g if j >= 5 else g
        return
    rng = random.Random(512621 + j)
    chrom, bp = POSITIONS[j]
    p = (.16, .63, .28, .45, .7, .24, .34)[j % 7]
    for code in sex:
        male_x = chrom == 23 and code == 1 and 2699521 <= bp <= 155701382
        g = int(rng.random() < p)
        yield 2 * g if male_x else g + int(rng.random() < p)


def bed(folder, sex):
    packed = bytearray(b"\x6c\x1b\x01")
    bim = []
    for j, (chrom, bp) in enumerate(POSITIONS):
        first, second = ALLELES[j % 4]
        bim.append(f"{chrom} r{j} 0 {bp} {first} {second}")
        for i, g in enumerate(calls(j, sex)):
            if i % 4 == 0:
                packed.append(0)
            if not 2 <= j <= 7 and (i * 3 + j) % 37 == 0:
                g = -1
            packed[-1] |= {2: 0, -1: 1, 1: 2, 0: 3}[g] << (2 * (i % 4))
    (folder / "example.bim").write_bytes(("\n".join(bim) + "\n").encode())
    (folder / "example.bed").write_bytes(packed)


def probabilities(i, j, g, sex, scale, rng):
    """Unphased P(first/first), P(first/second) in integer units."""
    if 2 <= j <= 7:
        # Recessive posterior sums at 2 +/- one unit and exactly 2. Swap the
        # alleles in the second group to test --ref-first and common ALT.
        delta = (j - 2) % 3 - 1
        rare = {1: scale, 3: scale + min(delta, 0), 7: max(delta, 0)}.get(i, 0)
        het = scale if 20 <= i < 40 else 0
        return (scale - rare - het if j >= 5 else rare), het
    chrom, bp = POSITIONS[j]
    err = round(scale * rng.random() * (.012, .09, .32, .0)[j % 4])
    if chrom == 23 and sex == 1 and 2699521 <= bp <= 155701382:
        return (scale - err if g == 2 else err), 0
    if g == 1:
        return err // 2, scale - err
    return (scale - err if g == 2 else err // 4), err - err // 4


def bgen(keys, sex, bits, missing=False):
    """Oxford layout 2 with zlib, distinct SNPID/RSID, unphased biallelic diploid calls."""
    def string(value, fmt="<H"):
        data = value.encode("ascii")
        return struct.pack(fmt, len(data)) + data

    n = len(keys)
    rng = random.Random(512621)
    sample_block = b""
    flags = 9  # layout 2 and zlib
    if bits == 16:
        ids = b"".join(string(key) for key in keys)
        sample_block = struct.pack("<II", 8 + len(ids), n) + ids
        flags |= 1 << 31
    out = bytearray(struct.pack("<IIII4sI", 20 + len(sample_block), 20, len(POSITIONS), n, b"bgen", flags))
    out += sample_block
    for j, (chrom, bp) in enumerate(POSITIONS):
        out += string(f"v{j}") + string(f"r{j}") + string(str(chrom)) + struct.pack("<IH", bp, 2)
        first, second = ALLELES[j % 4]
        out += string(first, "<I") + string(second, "<I")
        ploidy = bytearray()
        probs = bytearray()
        for i, g in enumerate(calls(j, sex)):
            pair = probabilities(i, j, g, sex[i], (1 << bits) - 1, rng)
            if missing and j == 0 and i == 10:
                # A single internal missing call exposes older fast-reader indexing.
                pair = None
            ploidy.append(130 if pair is None else 2)
            probs += struct.pack("<BB" if bits == 8 else "<HH", *(pair or (0, 0)))
        raw = struct.pack("<IHBB", n, 2, 2, 2) + ploidy + bytes([0, bits]) + probs
        # Level zero emits a single stored DEFLATE block for each of these small records.
        # This makes the exact file hashes reproducible across Python/zlib versions.
        compressed = zlib.compress(raw, level=0)
        out += struct.pack("<II", 4 + len(compressed), len(raw)) + compressed
    return bytes(out)


def fixture(folder):
    """Synthetic samples only, with reversed covariate, outcome and LOCO input order."""
    folder.mkdir()
    rng = random.Random(205192)
    n = 600
    sex = [1 + i % 2 for i in range(n)]
    ids = [f"f{i} i{i}" for i in range(n)]
    keys = [x.replace(" ", "_") for x in ids]

    def write(name, lines):
        (folder / name).write_bytes(("\n".join(lines) + "\n").encode())

    write("example.fam", [f"{key} 0 0 {s} -9" for key, s in zip(ids, sex)])
    bed(folder, sex)
    write("example.sample", ["ID_1 ID_2 missing sex", "0 0 0 D"] +
          [f"{key} 0 {s}" for key, s in zip(ids, sex)])
    (folder / "example.bgen").write_bytes(bgen(keys, sex, 8))
    (folder / "missing.bgen").write_bytes(bgen(keys, sex, 8, missing=True))
    (folder / "example16.bgen").write_bytes(bgen(keys, sex, 16))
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
    """Keep the 2.2.4 missing-probability probe separate from the complete panel."""
    for trait in ("QT", "BT"):
        for kind in ("bed", "bgen"):
            for test in ("dominant", "recessive"):
                threshold = 2 if test == "recessive" and version != "2.2.4" else None
                base = f"{trait}-{kind}-{test}"
                bit_depth = 0 if kind == "bed" else 8

                def case(suffix="", *, order="last", build="b38", bits=bit_depth, missing=False,
                         correction="none", min_homs=threshold):
                    return dict(name=base + suffix, trait=trait, stratum="combined", order=order,
                                build=build, mac=5, info=None, bits=bits, skip=False, correction=correction,
                                test=test, format=kind, min_homs=min_homs, missing=missing)

                yield case()
                yield case("-reverse", order="first", build="b37")
                if kind == "bgen":
                    if version in ("2.2.4", "4.1.3"):
                        yield case("-missing", missing=True, min_homs=None)
                    if version == "4.1.3":
                        yield case("-16bit", bits=16)
                if trait == "BT" and version == "4.1.3":
                    for correction in ("firth", "firth-approx"):
                        yield case("-" + correction, correction=correction)


def commands(version, case):
    t = case["trait"]
    if case["format"] == "bed":
        genotype = ["--bed", "example"]
    else:
        data = "missing.bgen" if case["missing"] else "example16.bgen" if case["bits"] == 16 else "example.bgen"
        genotype = ["--bgen", data, "--sample", "example.sample"]
    flags = ["--step", "2", *genotype, "--test", case["test"],
             "--" + t.lower(), "--phenoFile", "phenotypes.txt",
             "--phenoColList", t, "--covarFile", "covar.txt", "--covarColList", "AGE",
             "--bsize", "10", "--threads", "1", "--pred", t + ".list",
             "--minMAC", str(case["mac"]), "--out", case["name"]]
    if case["min_homs"] is not None:
        flags.extend(["--minHOMs", str(case["min_homs"])])
    if version == "4.1.3":
        flags.extend(["--seed", "17"])
    if version not in ("2.2.4", "3.1.1"):
        flags.extend(["--par-region", "hg19" if case["build"] == "b37" else "hg38"])
    if case["order"] == "first":
        flags.append("--ref-first")
    if case["correction"] != "none":
        flags.extend(["--firth", "--pThresh", "0.5"])
        if case["correction"] == "firth-approx":
            flags.append("--approx")
    return flags


def sha(data):
    return hashlib.sha256(data).hexdigest()


def upstream(out, version, pin):
    with tempfile.TemporaryDirectory(prefix="regenie-nonadditive-") as tmp:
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
