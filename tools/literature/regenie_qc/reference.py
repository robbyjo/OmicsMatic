#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Synthetic panel QC and single-shard association controls for the pinned REGENIE binary."""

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
VERSION = "4.1.3"
PROFILES = ("r038-hrc", "r038-topmed", "r040-ukb", "p250-ukb")
ID_FIELD = dict(zip(PROFILES, ("rsid", "snpid", "snpid", "rsid")))
MAF_SOURCE = dict(zip(PROFILES, ("panel", "dosage", "panel", "none")))
N = 804
SHARDS = (1, 2)
MARKERS = 20
ALLELES = (("A", "G"), ("C", "T"), ("G", "A"), ("T", "C"))
# External release statistics intentionally differ from the test sample summaries.
INFO = {0: "0.3", 1: "0.300000000000000001", 2: "0.7", 3: "0.700000000000000001",
        8: "NA", 14: "0.2", 19: "-0.25"}
MAF = {4: "0.0001", 5: "0.000100000000000001", 6: "0.01", 7: "0.010000000000000001",
       9: "NA", 14: "."}


def marker(shard, j):
    return f"v{shard}_{j}", f"rs{shard * 100000 + j}", 81001 + j * 17, *ALLELES[j % 4]


def expected(profile):
    """Prespecified decisions for both shards. No Java output contributes to these controls."""
    hrc = profile == "r038-hrc"
    hard = profile in ("r038-hrc", "r038-topmed")
    p250 = profile == "p250-ukb"
    samples = list(range(3 if hard else 1, N - 1))
    decisions, names, variants, admitted = {}, {}, {}, {}
    for shard in SHARDS:
        variants[shard], admitted[shard] = [], []
        for j in range(MARKERS):
            snpid, rsid, *_ = marker(shard, j)
            names[rsid] = snpid
            reasons = []
            if j == 8:
                reasons.append("missing_info")
            elif j in (0, 14, 19) or (not hard and j in (1, 2)):
                reasons.append("info")
            if hrc or profile == "r040-ukb":
                if j in (9, 14):
                    reasons.append("missing_maf")
                elif j == 4 or (not hrc and j in (5, 6)):
                    reasons.append("maf")
            if hard and j in (11, 12):
                reasons.append("hard_missing")
            if hard and j == 13:
                reasons.append("hwe")
            decisions[rsid] = ",".join(reasons) or "keep"
            if not reasons:
                variants[shard].append(rsid)
                if not p250 or j != 15:
                    admitted[shard].append(rsid)
    return dict(samples=samples, decisions=decisions, names=names, variants=variants, admitted=admitted)


def qc_args(profile):
    args = ["imputed-panel", "qc", "--input", "panels.tsv", "--sample", "example.sample",
            "--omit", "omit.txt", "--profile", profile, "--id-field", ID_FIELD[profile]]
    if MAF_SOURCE[profile] != "none":
        args.extend(["--maf-source", MAF_SOURCE[profile]])
    if profile.startswith("r038-"):
        args.extend(["--hard-gap", "0.1"])
    return args


def probabilities(shard, j):
    """Generate unphased first/first and first/second posterior masses in units of 1/255."""
    rng = random.Random(14711 * shard + j)
    p = (0.39, 0.44, 0.49, 0.6, 0.53)[j % 5]
    if j in (15, 16, 17):
        # Exactly 399, 400, 401 minor copies after the two external omissions.
        # The two additional R038 sample exclusions are reference homozygotes.
        het = 299 + j - 15
        genotypes = [2] * 50 + [1] * het + [0] * (750 - het)
        rng.shuffle(genotypes)
        calls = [0] * 3 + genotypes + [0]
    elif j == 13:
        # Near-equal homozygote groups with no heterozygotes.
        calls = [2 * (i % 2) for i in range(N)]
    else:
        calls = [int(rng.random() < p) + int(rng.random() < p) for _ in range(N)]
    for i, g in enumerate(calls):
        # R038 removes i1 at 2/40 and i2 at 3/40. Every other eligible
        # participant fails at most one hard call over the two chromosomes.
        if i == 1 and j == 3:
            yield None
            continue
        if i == 2 and (shard, j) in ((1, 1), (1, 4), (2, 6)):
            yield (127, 128)
            continue
        if j in (10, 11, 12):
            # Distinct participants at 79, 80, 81 out of 800 hard calls missing.
            first = 3 + (shard - 1) * 240 + (0, 79, 159)[j - 10]
            if first <= i < first + j + 69:
                yield None if j == 10 else (127, 128)
                continue
        if j == 18:
            # Retain these dosages for hard-gap 0.1, while testing fractional INFO.
            error = rng.randint(1, 18)
            yield ((0, error), (error, 255 - error), (255 - error, error))[g]
        else:
            yield ((0, 0), (0, 255), (255, 0))[g]


def bgen(shard):
    """One autosome, unphased diploid BGEN layout 2, no embedded IDs, zlib."""
    def string(s, fmt="<H"):
        raw = s.encode("ascii")
        return struct.pack(fmt, len(raw)) + raw

    out = bytearray(struct.pack("<IIII4sI", 20, 20, MARKERS, N, b"bgen", 9))
    for j in range(MARKERS):
        snpid, rsid, pos, a, b = marker(shard, j)
        out += string(snpid) + string(rsid) + string(str(shard)) + struct.pack("<IH", pos, 2)
        out += string(a, "<I") + string(b, "<I")
        pairs = list(probabilities(shard, j))
        ploidy = bytes(130 if pair is None else 2 for pair in pairs)
        packed = bytes(v for pair in pairs for v in (pair or (0, 0)))
        raw = struct.pack("<IHBB", N, 2, 2, 2) + ploidy + bytes([0, 8]) + packed
        compressed = zlib.compress(raw, level=0)
        out += struct.pack("<II", len(compressed) + 4, len(raw)) + compressed
    return bytes(out)


def fixture(folder):
    """Write an artificial cohort and independently specified REGENIE selection files."""
    folder.mkdir()

    def write(name, data):
        (folder / name).write_bytes(("\n".join(data) + "\n").encode("ascii"))

    rng = random.Random(538789)
    ids = [f"f{i} i{i}" for i in range(N)]
    keys = [key.replace(" ", "_") for key in reversed(ids)]
    write("example.sample", ["ID_1 ID_2 missing sex", "0 0 0 D"] +
          [f"{key} 0 {1 + i % 2}" for i, key in enumerate(ids)])
    write("omit.txt", ["i0", "i803"])
    write("panels.tsv", ["chrom\tbgen\tmfi"] + [f"{s}\tchr{s}.bgen\tchr{s}.mfi" for s in SHARDS])
    for s in SHARDS:
        (folder / f"chr{s}.bgen").write_bytes(bgen(s))
        metrics = []
        for j in range(MARKERS):
            snpid, rsid, pos, a, b = marker(s, j)
            maf, info = MAF.get(j, "0.41"), INFO.get(j, "0.91")
            metrics.append(f"{snpid} {rsid} {pos} {a} {b} {maf} {a} {info}")
        write(f"chr{s}.mfi", metrics)
    ph, cov = ["FID IID QT BT"], ["FID IID AGE"]
    for i in reversed(range(N)):
        age = 30 + i % 49
        y = 4 * rng.random() + .03 * age
        b = int(rng.random() < .26 + age / 600)
        ph.append(f"{ids[i]} {y:.8f} {b}")
        cov.append(f"{ids[i]} {age}")
    write("phenotypes.txt", ph)
    write("covar.txt", cov)
    for t in ("QT", "BT"):
        lines = ["FID_IID " + " ".join(keys)]
        for k in range(1, 24):
            lines.append(str(k) + " " + " ".join(str(rng.randrange(-100, 101) / 500) for _ in keys))
        write(t + ".loco", lines)
        write(t + ".list", [f"{t} {t}.loco"])
    for profile in PROFILES:
        plan = expected(profile)
        write(profile + ".keep", [ids[i] for i in plan["samples"]])
        for s in SHARDS:
            write(f"{profile}-{s}.extract", plan["variants"][s])


def cases(version):
    """Vary trait, shard, reference allele, panel profile, ID field and binary correction."""
    if version != VERSION:
        raise ValueError("Expected REGENIE " + VERSION)
    for profile in PROFILES:
        for shard in SHARDS:
            for trait in ("QT", "BT"):
                base = dict(name=f"{profile}-{shard}-{trait}", profile=profile, shard=shard,
                            trait=trait, test="additive", format="bgen", id_field=ID_FIELD[profile],
                            maf_source=MAF_SOURCE[profile], order="last" if shard == 1 else "first",
                            mac=400 if profile == "p250-ukb" else 5, correction="none")
                yield base
                if profile == "p250-ukb" and trait == "BT":
                    yield dict(base, name=base["name"] + "-approx", correction="firth-approx")


def commands(version, case):
    if version != VERSION:
        raise ValueError("Expected REGENIE " + VERSION)
    profile, shard, t = case["profile"], case["shard"], case["trait"]
    args = ["--step", "2", "--bgen", f"chr{shard}.bgen", "--sample", "example.sample",
            "--keep", profile + ".keep", "--extract", f"{profile}-{shard}.extract",
            "--" + t.lower(), "--phenoFile", "phenotypes.txt", "--phenoColList", t,
            "--covarFile", "covar.txt", "--covarColList", "AGE", "--bsize", "10",
            "--threads", "1", "--pred", t + ".list", "--seed", "17",
            "--minMAC", str(case["mac"]), "--out", case["name"]]
    if case["order"] == "first":
        args.append("--ref-first")
    if case["correction"] == "firth-approx":
        args.extend(["--firth", "--approx", "--pThresh", "0.5"])
    return args


def sha(data):
    return hashlib.sha256(data).hexdigest()


def upstream(out, version, pin):
    with tempfile.TemporaryDirectory(prefix="regenie-panel-qc-") as tmp:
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
            record["runs"][case["name"]] = dict(argv=args, sha256=sha(body))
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
        upstream(args.out, VERSION, json.loads(RELEASES.read_bytes())[VERSION]["linux"])
    except (PermissionError, FileNotFoundError, URLError, ConnectionError, TimeoutError) as e:
        print("SKIP3.", e, "Check permitted download and runtime access.", file=sys.stderr)
        return 3
    except Exception as e:
        print("FAIL2.", e, "Check the selected runtime and controls. Retry in a new directory.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
