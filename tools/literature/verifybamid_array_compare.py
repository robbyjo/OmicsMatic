"""Compare packaged Java and upstream VerifyBamID runs with the unwrapped originals on a public array control."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess

VERSIONS = ("1.1.1", "1.1.3")
MODES = ("site", "self", "best")
TOLERANCE = {"FREEMIX": "0.00001", "CHIPMIX": "0.00001", "FREELK0": "0.02", "FREELK1": "0.02",
             "CHIPLK0": "0.02", "CHIPLK1": "0.02", "AVG_DP": "0.01", "DPREF": "0.001",
             "RDPHET": "0.0001", "RDPALT": "0.0001"}


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def compare(original, packaged, numeric):
    expected, observed = table(original), table(packaged)
    if len(expected) != len(observed) or not expected:
        raise ValueError("Output row count mismatch for " + str(packaged))
    increments = {}
    for left, right in zip(expected, observed):
        if list(left) != list(right):
            raise ValueError("Unexpected output columns in " + str(packaged))
        for key, value in left.items():
            other = right[key]
            if not numeric or key not in TOLERANCE or value == "NA" or other == "NA":
                if value != other:
                    raise ValueError(f"{packaged} {key}: {value} != {other}")
            else:
                diff = abs(Decimal(value) - Decimal(other))
                if diff > Decimal(TOLERANCE[key]):
                    raise ValueError(f"{packaged} {key}: {value} != {other}, exceeds tolerance {TOLERANCE[key]}")
                if diff:
                    increments[key] = str(max(diff, Decimal(increments.get(key, "0"))))
    return dict(rows=len(observed), identical_table_bytes=digest(original) == digest(packaged),
                observed_absolute_differences=increments, original_sha256=digest(original), packaged_sha256=digest(packaged))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ["stage", "jar", "bam", "runtime-root", "out"]:
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    vcf = args.stage / "NA12878-omni-exome.vcf"
    marker = json.loads((args.stage / "panel-receipt.json").read_text())
    if digest(vcf) != marker["control_vcf_sha256"] or digest(args.bam) != marker["source_bam_sha256"]:
        raise ValueError("Public exome or array input checksum mismatch")
    runs = []
    for version in VERSIONS:
        exe = args.runtime_root / version / "bin" / "verifyBamID"
        for mode in MODES:
            for operation in ["estimate-original", "estimate"]:
                dest = args.out / (version + "-" + mode + "-" + operation)
                cmd = ["java", "-Xmx3g", "-jar", str(args.jar), "verifybamid", operation, "--bam", str(args.bam),
                       "--vcf", str(vcf), "--out", str(dest), "--mode", mode, "--runtime-version", version,
                       "--ignore-rg", "true", "--no-config", "--no-log"]
                if operation == "estimate-original":
                    cmd.extend(["--executable", str(exe)])
                with (args.out / (dest.name + ".log")).open("wb") as log:
                    result = subprocess.run(cmd, stdout=log, stderr=log)
                if result.returncode:
                    raise RuntimeError(f"{operation} {version} {mode} returned {result.returncode}. Read {dest.name} command log.")
                files = ["selfSM", "depthSM"] + (["bestSM"] if mode == "best" else [])
                checks = {}
                for name in files:
                    stock = args.stage / "stock" / version / mode / ("verify." + name)
                    produced = dest / (name + ".tsv")
                    checks[name] = compare(stock, produced, numeric=operation == "estimate" and name != "depthSM")
                    if operation == "estimate-original" and not checks[name]["identical_table_bytes"]:
                        raise ValueError("Original adapter changed the bytes of " + str(stock))
                runs.append(dict(version=version, mode=mode, command=operation, checks=checks,
                                 returned=table(dest / "selfSM.tsv"), best=table(dest / "bestSM.tsv") if mode == "best" else []))
    receipt = dict(jar_sha256=digest(args.jar), public_bam_sha256=marker["source_bam_sha256"],
                   array_vcf_sha256=marker["control_vcf_sha256"], prespecified_absolute_tolerances=TOLERANCE,
                   runs=runs, comparisons=sum(len(run["checks"]) for run in runs))
    (args.out / "results.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
