# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare OmicsMatic with an installed Dipcall v0.1 kit on Linux.

The default reference is deterministic and synthetic. Optionally supply one
uncompressed 150–350 kb human chr22 interval with --reference. The interval
uses local coordinates from 1. The controls never require participant data.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import random
import re
import shutil
import signal
import subprocess
import sys
import tempfile


BED = "calls.dip.bed"
VCF = "calls.dip.vcf.gz"
DELETION = 83
SEED = 47001


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def reference(path):
    if path is None:
        return "".join(random.Random(SEED).choices("ACGT", k=180000))
    lines = path.read_text(encoding="ascii").splitlines()
    if not lines or not lines[0].startswith(">") or any(s.startswith(">") for s in lines[1:]):
        raise ValueError("Supply exactly one uncompressed chr22 interval in FASTA format.")
    if not re.fullmatch(r">(?:chr)?22(?::[0-9]+-[0-9]+)?", lines[0].split()[0]):
        raise ValueError("Expected a reference record named chr22 or 22, optionally with an interval.")
    seq = "".join(line.strip() for line in lines[1:]).upper()
    if not 150000 <= len(seq) <= 350000 or set(seq) - set("ACGTN"):
        raise ValueError("Expected 150000–350000 bases of DNA (A, C, G, T or N).")
    return seq


def site(seq, fifth, span):
    # Choose well-separated edits in unambiguous sequence with unique flanks.
    target = len(seq) * fifth // 5
    for offset in range(len(seq) // 16):
        for i in (target + offset, target - offset):
            if "N" in seq[i - 500:i + span + 500]:
                continue
            if span > 1 and (seq[i - 1] == seq[i + span - 1] or seq[i] == seq[i + span]):
                continue
            if seq.count(seq[i - 45:i]) == 1 and seq.count(seq[i + span:i + span + 45]) == 1:
                return i
    raise ValueError("Choose a chr22 interval with unique flanking sequence and fewer gaps.")


def plant(seq):
    # Zero-based edit locations. Dipcall orders the haplotypes paternal, maternal.
    substitutions = {}
    for fifth, genotype in ((1, "1|0"), (2, "0|1"), (3, "1|1")):
        i = site(seq, fifth, 1)
        substitutions[i] = (seq[i], seq[i].translate(str.maketrans("ACGT", "GTAC")), genotype)
    cut = site(seq, 4, DELETION)
    copies = [list(seq), list(seq)]
    for i, (_, alt, gt) in substitutions.items():
        for copy, value in zip(copies, gt.split("|"), strict=True):
            if value == "1":
                copy[i] = alt
    del copies[0][cut:cut + DELETION]
    return ("".join(copies[0]), "".join(copies[1])), substitutions, cut


def write_inputs(directory, seq, pair):
    directory.mkdir()
    for name, header, dna in (("ref.fa", "chr22", seq), ("pat.fa", "h1", pair[0]),
                              ("mat.fa", "h2", pair[1])):
        with (directory / name).open("x", encoding="ascii", newline="\n") as stream:
            stream.write(">" + header + "\n")
            for pos in range(0, len(dna), 80):
                stream.write(dna[pos:pos + 80] + "\n")


def run(command, cwd, env, stdout, stderr, timeout=300):
    # Give each invocation a private process group, including workers spawned by make.
    with subprocess.Popen(command, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                          stdout=stdout, stderr=stderr, start_new_session=True) as child:
        try:
            return child.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            try:
                os.killpg(child.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass
            child.wait()
            raise RuntimeError("Control exceeded its time limit.") from None


def original(directory, kit, samtools, make, env):
    (directory / "kit").symlink_to(kit, target_is_directory=True)
    with tempfile.NamedTemporaryFile(prefix="dipcall-direct-", suffix=".log", delete=False) as log:
        try:
            steps = [
                ("index", [samtools, "faidx", "ref.fa"]),
                ("generate", ["kit/run-dipcall", "-t", "1", "calls", "ref.fa", "pat.fa", "mat.fa"]),
                ("workflow", [make, "-j1", "-f", "workflow.mk"]),
            ]
            for label, command in steps:
                log.write(("Stage " + label + "\n").encode())
                log.flush()
                if label == "generate":
                    with (directory / "workflow.mk").open("xb") as stream:
                        code = run(command, directory, env, stream, log)
                else:
                    code = run(command, directory, env, log, log)
                if code:
                    raise RuntimeError(f"Direct Dipcall {label} exited with {code}.")
            for name in (BED, VCF):
                if not (directory / name).is_file():
                    raise RuntimeError("Missing direct Dipcall output.")
        except Exception:
            log.write(b"\nFAILED direct control\n")
            log.flush()
            print("Direct control failed. Private temporary diagnostic log:", log.name, file=sys.stderr)
            raise
    Path(log.name).unlink()


def inspect(raw_bed, raw_vcf, seq, substitutions, cut):
    intervals = []
    for line in raw_bed.decode("ascii").splitlines():
        chrom, left, right, *_ = line.split("\t")
        assert chrom == "chr22" and 0 <= int(left) < int(right) <= len(seq), "Invalid BED interval"
        assert not intervals or intervals[-1][1] <= int(left), "Unsorted or overlapping BED intervals"
        intervals.append((int(left), int(right)))
    assert intervals, "No diploid intervals"
    lines = raw_vcf.decode("utf8").splitlines()
    assert sum(line.startswith("#CHROM\t") for line in lines) == 1, "Missing or repeated VCF header"
    found = {}
    deletions = 0
    for line in lines:
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        assert len(fields) == 10 and fields[0] == "chr22", "Unexpected VCF layout"
        pos = int(fields[1]) - 1
        ref, alt = fields[3:5]
        assert pos >= 0 and ref and ref == seq[pos:pos + len(ref)], "VCF REF mismatch"
        gt = fields[9].split(":")[fields[8].split(":").index("GT")]
        if len(ref) == len(alt) == 1:
            assert pos not in found, "Repeated SNP"
            found[pos] = (ref, alt, gt)
        else:
            assert cut is not None and gt == "1|0" and len(ref) - len(alt) == DELETION, "Unexpected indel"
            # Reconstruct the edited haplotype rather than requiring a particular VCF anchor.
            assert seq[:pos] + alt + seq[pos + len(ref):] == seq[:cut] + seq[cut + DELETION:], "Wrong deletion"
            deletions += 1
    assert found == substitutions, "SNP positions, alleles or phased genotypes differ from planted truth"
    assert deletions == int(cut is not None), "Wrong number of long deletions"
    return dict(intervals=len(intervals), covered_bases=sum(end - start for start, end in intervals),
                variants=len(found) + deletions, snps=len(found), long_deletions=deletions,
                heterozygous_snps=sum(gt != "1|1" for _, _, gt in found.values()),
                homozygous_snps=sum(gt == "1|1" for _, _, gt in found.values()),
                bed_sha256=digest(raw_bed), uncompressed_vcf_sha256=digest(raw_vcf))


def snapshot(root):
    return {p.relative_to(root).as_posix(): sha(p) for p in root.rglob("*") if p.is_file()}


def verify(root, seq, paths, kit, env, make):
    pair, substitutions, cut = plant(seq)
    cases = {}
    inputs = root / "controls"
    write_inputs(inputs, seq, pair)
    untouched = snapshot(inputs)

    def invoke(source, output, *, runtime=kit, repeated=False):
        args = [paths["java"], "-jar", paths["jar"], "dipcall", "--kit", runtime,
                "--reference", source / "ref.fa", "--paternal", source / "pat.fa",
                "--maternal", source / ("pat.fa" if repeated else "mat.fa"),
                "--out", output, "--no-config", "--no-log"]
        with (root / "cli.log").open("wb") as log:
            return run(args, root, env, log, log, timeout=420)

    def check(name, code):
        folder = root / name
        info = json.loads((folder / "analysis-status.json").read_bytes())
        assert info["exit_code"] == code, (name, "analysis status mismatch")
        warnings = (folder / "WARNINGS.md").read_bytes()
        assert warnings.strip(), (name, "empty warnings")
        if code:
            assert (b"SKIP3" if code == 3 else b"FAIL2") in warnings, (name, "missing warning")
            assert not any((folder / path).exists() for path in (BED, VCF)), (name, "unexpected result")
        if code == 0:
            assert b"QUAL 30" in warnings, "Missing fixed quality warning"
        if name == "no_change":
            assert info["status"] == "no_result" and b"NO_RESULT" in warnings
        cases[name] = dict(exit_code=code, status=info.get("status"))

    for name, source, haps, snps, deletion in (
        ("variants", inputs, pair, substitutions, cut),
        ("no_change", root / "identical", (seq, seq), {}, None),
    ):
        if source != inputs:
            write_inputs(source, seq, haps)
        before = snapshot(source)
        direct = root / ("direct-" + name)
        write_inputs(direct, seq, haps)
        assert snapshot(direct) == before, "Direct and CLI input bytes differ"
        original(direct, kit, paths["samtools"], make, env)
        expected_bed = (direct / BED).read_bytes()
        expected_vcf = gzip.decompress((direct / VCF).read_bytes())
        truth = inspect(expected_bed, expected_vcf, seq, snps, deletion)
        output = root / name
        assert invoke(source, output) == 0, (name, "packaged command failed")
        check(name, 0)
        assert snapshot(source) == before, (name, "input changed")
        assert (output / BED).read_bytes() == expected_bed, (name, "diploid intervals differ")
        assert gzip.decompress((output / VCF).read_bytes()) == expected_vcf, (name, "VCF content differs")
        cases[name].update(truth, direct_match=True)
        print(name, truth["intervals"], "intervals,", truth["variants"], "variants", flush=True)

    bad = root / "invalid.kit"
    bad.mkdir()
    (bad / "run-dipcall").write_bytes(b"#!/bin/sh\nexit 93\n")
    (bad / "run-dipcall").chmod(0o700)
    for name, runtime, repeated, expected in (
        ("missing_kit", root / "missing.kit", False, 3),
        ("invalid_kit", bad, False, 2),
        ("repeated_fasta", kit, True, 2),
    ):
        assert invoke(inputs, root / name, runtime=runtime, repeated=repeated) == expected, (name, "wrong exit")
        check(name, expected)
    output = root / "variants"
    before = snapshot(output)
    code = invoke(inputs, output)
    assert code != 0 and snapshot(output) == before, "Existing output was not protected"
    assert snapshot(inputs) == untouched, "Control inputs changed"
    cases["reused_output"] = dict(exit_code=code, status="refused", unchanged=True)
    return cases


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "kit", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--reference", type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new report path.")
    kit = args.kit.resolve(strict=True)
    java, make = shutil.which(args.java), shutil.which("make")
    expected = {
        "run-dipcall": "a17175332653d9f05eae3e92736dbd4b278bbc6b062ad93419d12867e85b42bb",
        "samtools": "13fc1a17c539c1b87b3b7f949b177d22548d4452d8d252c411b0c0b526493dc3",
        "k8": "a46551337c60d2549b0c169b73ebda7d20cffe9ab69ceed223a14026e1a09ca7",
        "bedtk": "5e7a15bcaa704e48f903ecb94c42d8b8701b6c5d074ed2dda5e858462dba9541",
        "minimap2": "7761af6d73d94ee80d652d3592e502f49b86a5275d3fc6b9348e1b2092b9e688",
        "dipcall-aux.js": "1649f6d6da2a178d93cebe15e33f2fddbb51c29cc3b3aad80dd382b855efd6ab",
        "htsbox": "fa96a777dec43cd818ea1419ef604e8aa580e50b8a2a0ba769550be5de43f909",
        "paftools.js": "c30a8e78e898dd5ed9755de8f7581494f7de8efdad3f418329b57cf473d9418b"
    }
    for name, value in expected.items():
        if not (kit / name).is_file() or sha(kit / name) != value:
            raise SystemExit("Supply the unmodified Dipcall 0.1 kit. Check " + name + ".")
    search = "/usr/bin:/bin"
    samtools = kit / "samtools"
    if not java or not make or not samtools or not (kit / "run-dipcall").is_file():
        raise SystemExit("Supply Java, GNU make, samtools and an installed Dipcall v0.1 kit.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True), verifier=Path(__file__),
                 samtools=Path(samtools).resolve(), runner=kit / "run-dipcall", make=Path(make).resolve())
    if args.reference:
        paths["reference"] = args.reference.resolve(strict=True)
    hashes = {key + "_sha256": sha(p) for key, p in paths.items()}
    seq = reference(args.reference)
    with tempfile.TemporaryDirectory(prefix="dipcall-check-") as tmp:
        root = Path(tmp).resolve()
        env = dict(PATH=search, HOME=str(root), TMPDIR=str(root), LC_ALL="C", OMP_NUM_THREADS="1")
        cases = verify(root, seq, paths, kit, env, paths["make"])
    assert hashes == {key + "_sha256": sha(p) for key, p in paths.items()}, "Verification input changed"
    report = dict(status="verified", cases=cases, reference_bases=len(seq),
                  sequence_sha256=digest(seq.encode("ascii")), deletion_bases=DELETION,
                  reference_mode="supplied_interval" if args.reference else "synthetic",
                  seed=None if args.reference else SEED, **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True)
        stream.write("\n")
    print("Verified", len(cases), "Dipcall controls.")


if __name__ == "__main__":
    main()
