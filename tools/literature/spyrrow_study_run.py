"""Run P167 slide/specimen inputs through the packaged OmicsMatic Spyrrow CLI."""
import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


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
    with (args.inputs / "cases.tsv").open(encoding="utf-8") as source:
        cases = list(csv.DictReader(source, delimiter="\t"))
    if args.case:
        requested = set(args.case)
        if not requested <= {r["case"] for r in cases}:
            parser.error("Unknown case")
        cases = [r for r in cases if r["case"] in requested]
    if digest(args.interactions) != "7f2f420b199ec184aa5c2bc9a17be5c55fa90eeb2f5f0afed823cb7bb89a90f0":
        parser.error("Supply the exported ordered Spyrrow P167 study reference")
    args.out.mkdir(parents=True, exist_ok=False)
    paths = dict(jar_sha256=digest(args.jar), reference_sha256=digest(args.interactions),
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
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=environment)
        return name, result.returncode
    with ThreadPoolExecutor(max_workers=args.workers) as pool, (args.out / "run-index.tsv").open("x", encoding="utf-8", newline="") as stream:
        index = csv.writer(stream, delimiter="\t", lineterminator="\n")
        index.writerow(["case", "status"])
        for name, status in pool.map(run_case, cases):
            index.writerow([name, status])
            stream.flush()


if __name__ == "__main__":
    main()
