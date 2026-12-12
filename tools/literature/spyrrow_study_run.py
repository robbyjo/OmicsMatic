"""Run P167 slide/specimen inputs through the packaged OmicsMatic Spyrrow CLI."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def complete(out, completed, skipped, failed, warned, reason=None):
    code = 2 if failed else 3 if skipped else 0
    status = "failed" if failed else "skipped" if skipped else "completed-with-warnings" if warned else "completed"
    report = dict(status=status, exit_code=code, completed=completed, skipped=skipped, failed=failed,
                  completed_with_warnings=warned)
    if reason:
        report["reason"] = reason
    (out / "analysis-status.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    if reason or skipped or failed or warned:
        lines = ["# P167 study " + status, ""]
        if reason:
            lines.append(reason)
        else:
            for label, cases in [("Failed", failed), ("Skipped", skipped), ("Completed with warnings", warned)]:
                if cases:
                    lines.append(f"{label} ({len(cases)}) " + ", ".join(cases))
            lines.extend(["", "Read CASE/WARNINGS.md and CASE.log for each listed case. "
                          "Restore missing inputs or runtimes for skipped cases. Correct the reported error for failed cases. "
                          "Retry affected cases with --case CASE and a new --out directory. "
                          "Completed cases have their own status and score files."])
        (out / "WARNINGS.md").write_text("\n\n".join(lines) + "\n", encoding="utf-8")
        print(f"P167 {status}. {reason or 'See per-case diagnostics.'} Read {out / 'WARNINGS.md'}.", file=sys.stderr)
    return code


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--interactions", type=Path, required=True)
    parser.add_argument("--python", type=Path)
    parser.add_argument("--graph", choices=["source", "p167"], default="source")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--case", action="append", help="One case ID from cases.tsv; repeatable. Default runs every case.")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive")
    if args.python and args.graph == "p167":
        parser.error("The original function uses the source graph. Run --graph p167 without --python.")
    try:
        args.out.mkdir(parents=True, exist_ok=False)
    except OSError as error:
        parser.error(f"Select a new writable output directory. {error}")
    try:
        with (args.inputs / "cases.tsv").open(encoding="utf-8") as source:
            reader = csv.DictReader(source, delimiter="\t")
            if "case" not in (reader.fieldnames or []):
                raise ValueError("Supply cases.tsv with a case column.")
            cases = list(reader)
        names = [row["case"] for row in cases]
        if (not names or len(set(names)) != len(names) or
                any(not name or name in (".", "..") or "/" in name or "\\" in name or ":" in name for name in names)):
            raise ValueError("Supply unique, nonempty case directory names in cases.tsv.")
        if args.case:
            requested = set(args.case)
            if not requested <= set(names):
                raise ValueError("Select a --case listed in cases.tsv.")
            cases = [row for row in cases if row["case"] in requested]
        reference_hash = digest(args.interactions)
        if reference_hash != "7f2f420b199ec184aa5c2bc9a17be5c55fa90eeb2f5f0afed823cb7bb89a90f0":
            raise ValueError("Supply the ordered P167 interaction TSV exported by spyrrow_reference.py.")
        jar_hash = digest(args.jar)
        if not shutil.which(args.java):
            raise FileNotFoundError(f"Supply a working Java executable with --java ({args.java}).")
        if args.python and not shutil.which(str(args.python)):
            raise FileNotFoundError(f"Supply the configured CPython interpreter with --python ({args.python}).")
    except FileNotFoundError as error:
        return complete(args.out, [], ["study"], [], [], f"SKIP3. {error} Restore the named prerequisite.")
    except (OSError, ValueError) as error:
        return complete(args.out, [], [], ["study"], [], f"FAIL2. {error}")
    paths = dict(jar_sha256=jar_hash, reference_sha256=reference_hash,
                 engine="original" if args.python else "native", distance_px=200, graph=args.graph, cases=len(cases))
    (args.out / "settings.json").write_text(json.dumps(paths, indent=2) + "\n", encoding="utf-8")
    def run_case(record):
        name = record["case"]
        inputs = args.inputs / name
        command = [args.java, "-Xmx2g", "-XX:ActiveProcessorCount=2", "-jar", str(args.jar),
                   "spyrrow", "communication", "--expression", str(inputs / "expression.tsv.gz"),
                   "--coordinates", str(inputs / "coordinates.tsv.gz"), "--interactions", str(args.interactions),
                   "--distance", "200", "--out", str(args.out / name), "--no-config", "--no-log"]
        if args.graph == "p167":
            command.extend(["--graph", "p167"])
        if args.python:
            command.extend(["--python", str(args.python)])
        environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
        with (args.out / (name + ".log")).open("w", encoding="utf-8") as log:
            try:
                result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=environment)
            except FileNotFoundError as error:
                print(f"SKIP3. {error}. Restore the executable.", file=log)
                return name, 3
            except OSError as error:
                print(f"FAIL2. {error}. Check the executable and inputs.", file=log)
                return name, 2
            if result.returncode == 0 and not (args.out / name / "scores.tsv.gz").is_file():
                print("FAIL2. The command exited without a score file. Verify the JAR and the case inputs.", file=log)
                return name, 2
        return name, result.returncode
    completed, skipped, failed, warned = [], [], [], []
    with ThreadPoolExecutor(max_workers=args.workers) as pool, (args.out / "run-index.tsv").open("x", encoding="utf-8", newline="") as stream:
        index = csv.writer(stream, delimiter="\t", lineterminator="\n")
        index.writerow(["case", "status"])
        for name, status in pool.map(run_case, cases):
            index.writerow([name, status])
            stream.flush()
            if status == 0:
                completed.append(name)
                if (args.out / name / "WARNINGS.md").is_file():
                    warned.append(name)
            elif status == 3:
                skipped.append(name)
            else:
                failed.append(name)
    return complete(args.out, completed, skipped, failed, warned)


if __name__ == "__main__":
    sys.exit(main())
