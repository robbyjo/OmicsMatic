# SPDX-License-Identifier: GPL-3.0-or-later
"""P027 verification. Compare all published window tables or run the Linux paired-read comparison."""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def metrics(path):
    with path.open(encoding="utf-8") as handle:
        return {row["metric"]: float(row["value"]) for row in csv.DictReader(handle, delimiter="\t")}


def run(cmd, cwd):
    result = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=3600)
    msg = result.stdout.decode(errors="replace")[-1300:]
    if result.returncode == 3:
        raise FileNotFoundError(msg)
    require(result.returncode == 0, msg)
    return result.stdout


def study(args, folder, tmp, cli):
    files = []
    for pin in read(folder / "sources.json")[:9]:
        p = args.inputs.resolve() / pin["name"]
        require(p.stat().st_size == pin["bytes"] and digest(p) == pin["sha256"], "Wrong file " + p.name)
        files.append(p)
    require(len(files) == 9 and files[-1].name == "RIP_seq_targets.R", "Incomplete source manifest")
    options = ["--nt-input1", "--nt-input2", "--tag-input1", "--tag-input2",
               "--nt-ip1", "--nt-ip2", "--tag-ip1", "--tag-ip2"]
    command = ["enrich"]
    for key, f in zip(options, files[:8], strict=True):
        command.extend((key, f))
    result = cli("genes", command)
    run([args.rscript, "--vanilla", folder / "compare.R", args.inputs.resolve(), result, tmp / "comparison.tsv"], tmp)
    checks = metrics(tmp / "comparison.tsv")
    require(checks["windows"] == 712244 and checks["genes"] == 46905, "GEO dimensions differ")
    return dict(study=checks, output_sha256={k: digest(result / k) for k in
                                            ("enrichment.tsv", "size-factors.tsv", "summary.tsv")})


def sam_digest(path):
    # Exclude @PG command paths. Compare all records in output order.
    with subprocess.Popen(["samtools", "view", path], stdout=subprocess.PIPE) as proc:
        h = hashlib.sha256()
        for row in proc.stdout:
            h.update(row)
        require(proc.wait() == 0, "SAM decoding failed")
        return h.hexdigest()


def linux(args, folder, tmp, cli):
    src = args.inputs.resolve()
    baseline = src / "direct"
    expected = read(baseline / "expected.json")
    for record in read(folder / "study.json")["paired_prefix"]:
        with gzip.open(src / "prefix" / record["derived"], "rb") as handle:
            h = hashlib.sha256()
            while block := handle.read(1024 * 1024):
                h.update(block)
            require(h.hexdigest() == record["uncompressed_sha256"], "Different read prefix")
    result = cli("aligned", ["align", "--r1", src / "prefix/R1.fastq.gz", "--r2", src / "prefix/R2.fastq.gz",
                              "--runtime", src / "runtime", "--star-index", src / "refs/star",
                              "--repeat-index", src / "refs/bt/rna", "--threads", "1"])
    counts = metrics(result / "summary.tsv")
    for name in ("raw_pairs", "trimmed_pairs", "unaligned_pairs"):
        require(counts[name] == expected[name], name)
    require(counts["output_rows"] == expected["eligible_reads"], "Mapped reads")
    bam = sam_digest(result / "unique.bam")
    require(bam == sam_digest(baseline / "unique.bam"), "Alignment record mismatch")
    tables = cli("windows", ["windows", "--bam", result / "unique.bam", "--genes", src / "refs/genes.bed"])
    summary = metrics(tables / "summary.tsv")
    for field, item in [("eligible_reads", "eligible_reads"), ("window_overlaps", "window_overlaps"),
                        ("input_records", "bam_records"), ("output_rows", "windows")]:
        require(summary[field] == expected[item], field)
    windows = digest(tables / "windows.tsv")
    require(windows == digest(baseline / "windows.tsv"), "Window counts or order differ")
    versions = {}
    for key, token in {"trim": "0.6.2", "fastqc": "0.11.8", "bowtie": "2.5.1", "star": "2.7.9a",
                       "picard": "2.18.7", "cutadapt": "4.9", "samtools": "", "zcat": ""}.items():
        lines = (result / (key + "-version.log")).read_text().splitlines()
        versions[key] = next(line.strip() for line in lines if line.strip() and token in line)
    return dict(alignment=counts, coverage=summary, sam_sha256=bam, windows_sha256=windows,
                versions=versions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--linux", action="store_true")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if os.path.lexists(args.out):
        raise FileExistsError(args.out)
    folder = Path(__file__).resolve().parent
    original = digest(args.jar)
    with tempfile.TemporaryDirectory(prefix="clap-") as scratch:
        tmp = Path(scratch)

        def cli(name, command):
            dest = tmp / name
            run([args.java, "-Xmx4g", "-jar", args.jar.resolve(), "clapanalysis", *command, "--out", dest], tmp)
            require(read(dest / "analysis-status.json")["status"] == "completed", "No result " + name)
            require("WARNING" in (dest / "WARNINGS.md").read_text(encoding="utf-8"), "Missing warning")
            return dest

        evidence = (linux if args.linux else study)(args, folder, tmp, cli)
    require(original == digest(args.jar), "JAR changed")
    evidence.update(status="verified", jar_sha256=original, verifier_sha256=digest(Path(__file__)),
                    sources_sha256=digest(folder / "sources.json"))
    body = json.dumps(evidence, allow_nan=False, indent=2) + "\n"
    with args.out.open("x", encoding="utf-8") as f:
        f.write(body)
    print("Verified", "paired prefix and windows" if args.linux else "GEO tables and scores")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIP3. Supply all inputs and required software or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print("FAIL2. Check hashes, counts, versions and output path.", exc, file=sys.stderr)
        sys.exit(2)
