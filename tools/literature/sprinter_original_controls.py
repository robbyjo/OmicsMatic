"""Exercise the installed command's non-success outcomes without a licensed runtime."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys


def check(jar, java, root, case, input_file, expected, text, *options):
    dest = root / case
    command = [java, "-jar", str(jar), "sprinter", "run-original", "--input", str(input_file),
               "--out", str(dest), *options]
    env = os.environ.copy()
    env.pop("SPRINTER_PYTHON", None)
    result = subprocess.run(command, capture_output=True, text=True, env=env, timeout=120)
    if result.returncode != expected:
        raise ValueError(f"{case}: expected exit {expected}, got {result.returncode}: {result.stderr}")
    status = json.loads((dest / "analysis-status.json").read_text())
    warning = (dest / "WARNINGS.md").read_text()
    if status["exit_code"] != expected or text not in warning or text not in result.stderr:
        raise ValueError(f"{case}: missing status or required action: {warning}")
    if any(dest.glob("*.tsv.gz")) or (dest / "work").exists():
        raise ValueError(f"{case}: unexpected product after unsuccessful run")
    print(f"{case}: {status['status']} ({expected})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True, help="A fresh test output directory")
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve(strict=True)
    help_result = subprocess.run([args.java, "-jar", str(jar), "sprinter", "run-original", "--help",
                                  "--no-config", "--no-log"], capture_output=True, text=True, timeout=120)
    if help_result.returncode != 0 or "SPRINTER_PYTHON" not in help_result.stdout:
        raise ValueError(f"Normal help routing failed: {help_result.stderr}")
    print("wrapped-help: passed (0)")
    input_file = work / "counts.tsv.gz"
    with gzip.open(input_file, "wt", encoding="utf-8") as writer:
        writer.write("CHR\tSTART\tEND\tCELL\tNORM_COUNT\tCOUNT\tRAW_RDR\n")
        writer.write("1\t0\t50000\ttoy cell\t2\t4\t1.0\n")
    check(jar, args.java, work, "no-interpreter", input_file, 3, "Provide the Python interpreter")
    check(jar, args.java, work, "missing-counts", work / "absent.tsv", 3, "Supply a readable input")
    check(jar, args.java, work, "missing-clones", input_file, 3, "Supply a readable fixclones",
          "--fixclones", str(work / "missing-clones.tsv"))
    plain = work / "headerless.tsv"
    plain.write_text("1\t0\t50000\ttoy cell\t2\t4\t1.0\n")
    check(jar, args.java, work, "headerless-counts", plain, 3, "Provide the Python interpreter")
    malformed = work / "bad.tsv"
    malformed.write_text("CHR\tSTART\tCELL\n1\t0\tbad\n")
    check(jar, args.java, work, "bad-counts", malformed, 2, "seven named count columns")
    check(jar, args.java, work, "bad-jobs", input_file, 2, "jobs must be in [1,", "--jobs", "0")
    check(jar, args.java, work, "bad-boolean", input_file, 2, "strictgc must be true or false",
          "--strictgc", "maybe")
    # This interpreter is isolated from both the caller's site-packages and user site.
    envdir = work / "empty-env"
    subprocess.run([sys.executable, "-m", "venv", "--without-pip", str(envdir)], check=True)
    interpreter = envdir / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    check(jar, args.java, work, "missing-distribution", input_file, 3, "No package metadata was found",
          "--python", str(interpreter))


if __name__ == "__main__":
    main()
