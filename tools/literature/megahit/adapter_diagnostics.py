#!/usr/bin/env python3
"""Verify original MEGAHIT normal entry, upstream failure and recovery with neutral read fixtures."""
import argparse
import bz2
import gzip
import hashlib
import json
from pathlib import Path
import random
import subprocess


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "runtime_root", "work", "report"):
        parser.add_argument("--" + name.replace("_", "-"), dest=name, type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    args = parser.parse_args()
    assert sha(args.jar) == args.sha256
    args.work.mkdir(mode=0o700)
    data = args.work / "neutral data (local)"
    data.mkdir()
    random_source = random.Random(719)
    sequence = "".join(random_source.choice("ACGT") for _ in range(3600))
    parts = [sequence[i:i + 111] for i in range(0, len(sequence) - 111, 5)]
    make_fastq = lambda rows: "".join(f"@r{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(rows))
    left = data / "R1 (neutral), a.fastq.gz"
    right = data / "R2 'neutral' file.bz2"
    left.write_bytes(gzip.compress(make_fastq(parts).encode(), mtime=0))
    right.write_bytes(bz2.compress(make_fastq([s[::-1].translate(str.maketrans("ACGT", "TGCA")) for s in parts]).encode()))
    sheet = data / "libraries.tsv"
    sheet.write_text(f"type\tread1\tread2\npaired\t{left.name}\t{right.name}\n")
    short = data / "short.fa"
    short.write_text(">short\nACGT\n")
    truncated = data / "bad.fq"
    truncated.write_text("@partial\nACGT\n+\n!!\n")
    wrong = data / "wrong/bin"
    wrong.mkdir(parents=True)
    for name in ("megahit", "megahit_core", "megahit_core_popcnt", "megahit_core_no_hw_accel"):
        prog = wrong / name
        prog.write_text("not a valid authenticated executable\n")
        prog.chmod(0o700)
    cases = []
    def run_case(label, rel, options, code, warning=None, runtime=None):
        out = args.work / label
        cmd = ["java", "-jar", str(args.jar), "megahit", "assemble-original", "--release", rel,
               "--runtime-dir", str(runtime or args.runtime_root / rel), "--out", str(out), *map(str, options)]
        result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=180)
        assert result.returncode == code, (label, result.returncode, result.stdout[-1500:])
        state = json.loads((out / "analysis-status.json").read_text())
        assert state["exit_code"] == code
        if warning:
            assert warning.lower() in (out / "WARNINGS.md").read_text().lower(), (label, result.stdout)
        if code:
            assert not any((out / name).exists() for name in ("log", "final.contigs.fa", "intermediate_contigs", "opts.txt", "options.json"))
        entry = {"case": label, "release": rel, "expected_exit": code, "actual_exit": result.returncode,
                 "status": state["status"], "warning_checked": warning}
        cases.append(entry)
        return out, entry

    run_case("missing-runtime", "1.2.9", ["--single", left], 3, "restore", data / "absent")
    run_case("wrong-program", "1.2.9", ["--single", left], 3, "authenticated", wrong.parent)
    run_case("missing-read", "1.2.9", ["--single", data / "missing.fa"], 3, "Read library")
    run_case("wrong-release", "1.1.3", ["--single", left], 2, "--release")
    run_case("invalid-k", "1.2.9", ["--single", left, "--k-list", "21,53"], 2, "increments")
    run_case("unmatched-files", "1.2.9", ["--reads1", left, "--reads2", short], 2, "unequal")
    run_case("odd-interleaved", "1.2.9", ["--interleaved", short], 2, "unpaired")
    run_case("incomplete-quality", "1.2.9", ["--single", truncated], 2, "quality")
    settings = ["--libraries", sheet, "--threads", "1", "--memory", "1000000000", "--k-list", "21,41"]
    for rel in ("1.1.4", "1.2.9"):
        output, case = run_case("normal paired " + rel, rel, [*settings, "--min-contig-len", "100", "--keep-intermediates", "true"],
                                0, "v1.1.3" if rel == "1.1.4" else None)
        log = (output / "log").read_text()
        assembled = (output / "final.contigs.fa").read_text().splitlines()
        case.update({"contigs": sum(line.startswith(">") for line in assembled),
                     "bases": sum(len(line) for line in assembled if not line.startswith(">")),
                     "original_final_sha256": sha(output / "final.contigs.fa"),
                     "version_banner": "MEGAHIT v1.1.3" if rel == "1.1.4" else "MEGAHIT v1.2.9"})
        assert case["contigs"] > 0 and case["bases"] >= 100 and case["version_banner"] in log and "ALL DONE." in log
        case["saved_main_k_fastas"] = sorted(f.name for f in (output / "intermediate_contigs").glob("k*.contigs.fa")
                                             if not f.name.endswith(".final.contigs.fa"))
        assert case["saved_main_k_fastas"]
    empty, case = run_case("valid-empty", "1.2.9", [*settings, "--min-contig-len", "100000"], 0, "zero contigs")
    assert (empty / "final.contigs.fa").stat().st_size == 0
    case["original_zero_length_fasta"] = True
    longer = data / "timeout-neutral.fa"
    random_long = random.Random(712)
    pattern = "".join(random_long.choices("ACGT", k=250000))
    with longer.open("w") as fasta:
        for i in range(0, len(pattern) - 151, 3):
            fasta.write(f">neutral{i}\n{pattern[i:i+151]}\n")
    stopped, case = run_case("original-timeout", "1.2.9", ["--single", longer, "--threads", "1", "--memory", "1000000000",
                                                            "--k-list", "21,41,63,83", "--timeout-seconds", "1"], 2, "exceeded")
    assert "MEGAHIT v1.2.9" in (stopped / "runtime.log").read_text()
    case["original_started"] = True
    report = {"status": "PASS", "producer_sha256": args.sha256, "count": len(cases), "cases": cases,
              "fixture_scope": "Reproducible neutral read strings, including gzip and bzip2, with whitespace, punctuation and a quote in original filenames."}
    args.report.write_bytes((json.dumps(report, indent=2) + "\n").encode())
    print("PASS", len(cases), "canonical original adapter checks")


if __name__ == "__main__":
    main()
