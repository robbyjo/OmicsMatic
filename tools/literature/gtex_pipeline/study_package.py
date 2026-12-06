"""Run both packaged expression modes on both study inputs in a new, producer-bound directory."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess


def checksum(path):
    result = sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(4 << 20), b""):
            result.update(block)
    return result.hexdigest()


def commands(study, python):
    collapse = study / "P157-gencode-v30-collapse-only.gtf"
    for tag, source, model in [("", "P157-preparation", collapse),
                               ("literal-", "P157-literal-collapsed", study / "P157-literal-collapsed/model.gtf.gz")]:
        prep = study / source
        args = ["--tpm", prep / "tpm.gct.gz", "--counts", prep / "count.gct.gz", "--gtf", model,
                "--sample-to-participant", prep / "sample-to-participant.tsv", "--prefix", "blood"]
        for mode in ["prepare-expression", "prepare-expression-original"]:
            yield "P157-" + tag + mode, mode, args + (["--python", python] if mode.endswith("-original") else [])
    for mode in ["aggregate-rsem", "aggregate-rsem-original"]:
        args = ["--rsem-list", study / "P182-preparation/rsem-list.txt", "--columns", "expected_count", "--prefix", "cartilage"]
        yield "P182-" + mode, mode, args + (["--python", python] if mode.endswith("-original") else [])


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["study", "python", "jar", "out"]:
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--sha256", required=True)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--java", default="java")
    a = p.parse_args()
    if checksum(a.jar) != a.sha256 or a.workers < 1:
        raise SystemExit("Check the production JAR SHA-256 and positive worker count.")
    root = a.out.absolute()
    root.mkdir()
    def run(item):
        name, op, opts = item
        cmd = [a.java, "-Xmx6g", "-jar", a.jar.absolute(), "gtex-pipeline", op, *opts, "--out", root / name]
        with (root/(name + ".log")).open("xb") as log:
            done = subprocess.run(list(map(str, cmd)), stdout=log, stderr=subprocess.STDOUT)
        return name, done.returncode
    with ThreadPoolExecutor(max_workers=a.workers) as jobs:
        exits = dict(jobs.map(run, commands(a.study.absolute(), a.python.absolute())))
    if checksum(a.jar) != a.sha256:
        raise RuntimeError("JAR changed during study execution")
    with (root / "producer.json").open("x") as out:
        json.dump(dict(sha256=a.sha256, bytes=a.jar.stat().st_size, command_exit_codes=exits), out, indent=2)
        out.write("\n")
    if any(exits.values()):
        raise SystemExit("A packaged study command failed. See the named log and output folder.")


if __name__ == "__main__":
    main()
