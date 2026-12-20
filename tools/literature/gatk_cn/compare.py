#!/usr/bin/env python3
"""Offline GATK copy-ratio comparison using official control inputs and an independent paper check."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PINS = json.loads((HERE / "inputs.json").read_text(encoding="utf8"))


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        sha = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            sha.update(block)
        return sha.hexdigest()


def run(folder, command, expected=0):
    proc = subprocess.run(command, cwd=folder, timeout=420, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, encoding="utf8", errors="replace")
    check(proc.returncode == expected, f"Expected exit {expected}, got {proc.returncode}. {proc.stdout[-1600:]}")
    return proc.stdout


def table(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.reader((row for row in stream if not row.startswith("@")), delimiter="\t"))


def check_statistics(log, path):
    lines = [s.split("SimpleCopyRatioCaller - ")[-1] for s in log.splitlines()
             if "SimpleCopyRatioCaller - " in s]
    original = [float(s.split()[-1]) for s in lines if s.startswith("Length-weighted")]
    counts = re.findall(r"(\d+) / (\d+) segments in copy-neutral region remain", log)
    _, row = table(path)
    check(len(original) == 4 and counts == [(row[3], row[0])], "Neutral segment counts differ")
    for a, b in zip(original, map(float, row[1:3] + row[4:6])):
        check((math.isnan(a) and math.isnan(b)) or abs(a - b) <= 5.01e-7,
              f"Baseline differs from GATK log precision. {a} vs {b}")
    return row[-1]


def verify(folder, result, log, mode):
    for name in ("calls.seg", "calls.igv.seg"):
        check(table(folder / name) == table(result / name), f"{name} differs for {mode}")
    models = sorted(p.name for p in folder.glob("sample.*"))
    check(models == sorted(p.name for p in result.glob("sample.*")), "Model output inventory differs")
    for name in models:
        check((folder / name).read_bytes() == (result / name).read_bytes(), f"Different {name}")
    status = check_statistics(log, result / "statistics.tsv")
    warnings = (result / "WARNINGS.md").read_text(encoding="utf8")
    check(status == "OK" or status in warnings, "Missing calibration warning")
    regions = table(result / "regions.tsv")[1:]
    calls = table(folder / "calls.seg")[1:]
    check(len(regions) == len(calls) > 0, "Missing calls")
    posterior = table(folder / "sample.modelFinal.seg")[1:] if models else []
    if models:
        check(len(posterior) == len(regions), "Lost model rows")
        check(sum(int(r[3]) for r in regions) == 93, "Incorrect ratio count")
        check(sum(int(r[7]) for r in regions) == {"paired": 1, "tumor": 2, "ratios": 0}[mode],
              "Incorrect allele count")
    for i, (row, call) in enumerate(zip(regions, calls)):
        check(row[:4] == call[:4] and row[5] == call[5], "Different coordinates, support or call")
        check(row[6] == ("NO_COPY_POINTS" if row[3] == "0" else status), "Wrong status")
        if models:
            expected = "NO_ALLELE_POINTS" if row[7] == "0" else "MEASURED"
            check(row[:4] + row[7:14] == posterior[i] and row[14] == expected, "Posterior mismatch")
        else:
            check(row[7:] == ["NA"] * 7 + ["NOT_MODELED"], "Unexpected allele results")
    return dict(segments=len(calls), model_tables=len(models), baseline=status,
                calls="".join(r[5] for r in calls))


def mixed_control(path):
    # Two contigs, unequal interval weights, a short neutral outlier, and a missing measurement.
    lines = ["@HD\tVN:1.6", "@SQ\tSN:1\tLN:5000", "@SQ\tSN:2\tLN:5000",
             "@RG\tID:GATKCopyNumber\tSM:control",
             "CONTIG\tSTART\tEND\tNUM_POINTS_COPY_RATIO\tMEAN_LOG2_COPY_RATIO"]
    for j, (span, mean) in enumerate([(150, "-0.01"), (201, "0.01"), (1, "0.12"), (75, "0"),
                                        (45, "-1"), (10, "1"), (200, "NaN")]):
        start = 1 + (j % 4) * 300
        count = 0 if mean == "NaN" else 1
        lines.append(f"{1+j//4}\t{start}\t{start+span-1}\t{count}\t{mean}")
    path.write_bytes(("\n".join(lines) + "\n").encode())


def paper(args, folder):
    workbook = args.inputs / "R006.xlsx"
    result = folder / "study.json"

    def test(path, code):
        return run(folder, [sys.executable, "-B", HERE / "r006.py", "--workbook", path, "--out", result], code)

    check("SKIP3" in test(folder / "absent.xlsx", 3), "Missing workbook recovery")
    check("FAIL2" in test(args.inputs / "normal.tsv", 2), "Invalid workbook accepted")
    check(not result.exists() and "WARNING" in test(workbook, 0), "Missing study warning")
    before = digest(result)
    check("FAIL2" in test(workbook, 2) and digest(result) == before, "Existing report overwritten")
    data = json.loads(result.read_text(encoding="utf8"))
    check(data["status"] == "PASS" and data["table5"]["samples"] == 100
          and data["table5"]["events"] == 145 and data["table5"]["positive"] == 48
          and data["table6"]["events_by_class"] == {"CN-LOH": 7, "gain": 1, "loss": 7}
          and data["reconciliation"] == dict(matched_samples=37, matching_counts=37,
                                              samples_without_detail=63, events_without_detail=130),
          "R006 published aggregates changed")
    return data

def compare(args, root, version, gatk, mode):
    base = root / (version + "-" + mode)
    folder, result = base / "original", base / "result"
    folder.mkdir(parents=True)
    original = [args.java, "-Duser.language=en", "-Duser.country=US", "-Xmx2048m",
                "-XX:ActiveProcessorCount=2", "-Djava.io.tmpdir=" + str(base), "-jar", gatk]
    cli = [args.java, "-jar", args.jar, "gatk-tools", "--no-log", "--no-config", "--out", result]
    extra = []
    if mode in ("control", "mixed", "wider"):
        if mode == "mixed":
            source = base / "mixed.seg"
            mixed_control(source)
            extra = ["--neutral-segment-copy-ratio-lower-bound", "0.85",
                     "--outlier-neutral-segment-copy-ratio-z-score-threshold", "1.5",
                     "--calling-copy-ratio-z-score-threshold", "2.5"]
            cli += ["--lower", "0.85", "--outlier-z", "1.5", "--calling-z", "2.5"]
        elif mode == "wider":
            source = root / (version + "-paired") / "original" / "sample.cr.seg"
            extra = ["--neutral-segment-copy-ratio-upper-bound", "1.2"]
            cli += ["--upper", "1.2"]
        else:
            source = args.inputs / "control.seg"
        cli += ["--method", "call-copy-ratio-segments", "--input", source]
    else:
        ratios = args.inputs / "ratios.tsv"
        model = ["ModelSegments", "--denoised-copy-ratios", ratios, "--output", folder, "--output-prefix", "sample"]
        cli += ["--method", "model-segments", "--ratios", ratios, "--gatk", gatk,
                "--gatk-version", version, "--java", args.java]
        if mode != "ratios":
            model += ["--allelic-counts", args.inputs / "tumor.tsv"]
            cli += ["--tumor-counts", args.inputs / "tumor.tsv"]
        if mode == "paired":
            model += ["--normal-allelic-counts", args.inputs / "normal.tsv"]
            cli += ["--normal-counts", args.inputs / "normal.tsv"]
        run(folder, original + model)
        source = folder / "sample.cr.seg"
    log = run(folder, original + ["CallCopyRatioSegments", "-I", source, "-O", folder / "calls.seg"] + extra)
    run(base, cli)
    summary = verify(folder, result, log, mode)
    print(version, mode, summary, flush=True)
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for key in ("inputs", "jar", "java", "gatk419", "gatk470", "report"):
        parser.add_argument("--" + key, type=lambda s: Path(s).resolve(), required=True)
    args = parser.parse_args()
    runtimes = {"4.1.9.0": args.gatk419, "4.7.0.0": args.gatk470}
    try:
        check(not args.report.exists(), "Choose a fresh report path")
        for name, item in PINS["files"].items():
            check(digest(args.inputs / name) == item["sha256"], "Check original bytes for " + name)
        for version, path in runtimes.items():
            check(digest(path) == PINS["runtimes"][version]["jar_sha256"], "Restore GATK " + version)
        check(args.java.is_file(), "Supply a Java executable path")
        report = dict(status="PASS", jar_sha256=digest(args.jar), pins_sha256=digest(HERE / "inputs.json"))
        with TemporaryDirectory() as directory:
            root = Path(directory).resolve()
            report["published_counts"] = paper(args, root)
            report["cases"] = {version: {mode: compare(args, root, version, path, mode)
                                        for mode in ("control", "mixed", "paired", "wider", "ratios", "tumor")}
                               for version, path in runtimes.items()}
        with args.report.open("x", encoding="utf8") as output:
            json.dump(report, output, indent=2, sort_keys=True)
            output.write("\n")
        print("PASS. Both original releases compared. Review baseline warnings before using any calls.")
        return 0
    except FileNotFoundError as error:
        print("SKIP3. Restore the missing files listed in inputs.json and check executable paths.", error,
              file=sys.stderr)
        return 3
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        print("FAIL2. Check the original inputs, Java version, output directory and comparison.", error,
              file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
