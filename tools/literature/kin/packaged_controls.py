"""Execute the production KIN CLI on the same pinned simulated inputs used by the direct original controls."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time


def fingerprints(path):
    return {x.relative_to(path).as_posix(): hashlib.sha256(x.read_bytes()).hexdigest()
            for x in sorted(path.rglob("*")) if x.is_file()}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work", type=Path)
    cli.add_argument("jar", type=Path)
    cli.add_argument("dest", type=Path)
    args = cli.parse_args()
    work, jar, dest = map(Path.resolve, [args.work, args.jar, args.dest])
    dest.mkdir()
    fixture = work / "bam-control"
    original = fingerprints(fixture)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", NUMBA_NUM_THREADS="1")
    calls = {}

    def run(name, operation, flags):
        cmd = ["java", "-jar", str(jar), "kin", operation, *map(str, flags), "--out", str(dest / name)]
        start = time.monotonic()
        with (dest / (name + ".console")).open("xb") as out:
            result = subprocess.run(cmd, stdout=out, stderr=subprocess.STDOUT, env=env)
        calls[name] = dict(exit=result.returncode, seconds=round(time.monotonic()-start, 2))
        if result.returncode:
            raise RuntimeError(name + " failed; see " + str(dest / (name + ".console")))

    py = ["--python", sys.executable]
    for name, options in [("prepare", ["--contamination","0","--sort-index","0","--roh","1"]),
                           ("corrected",["--contamination",".21","--estimates",fixture/"contamination.tsv","--sort-index","1","--roh","0"])]:
        run(name, "prepare", [*py,"--bam-dir",fixture/"bams","--bed",fixture/"panel.bed","--targets",fixture/"targets.txt",
                              "--interval","1000000","--threshold","10","--chromosomes","2","--cores","4",*options])
    for name, source, targets in [("toy", work/"toy-prepared", work/"toy-prepared"/"target_samples.txt"),
                                  ("chain", dest/"prepare"/"results", fixture/"targets.txt")]:
        run(name, "infer", [*py,"--input",source,"--cores","12"])
        run("summary-"+name,"summarize",["--input",dest/name/"results","--targets",targets])
    for case in ("first-only","mixed","no-ibd1","tie","unsupported"):
        source = work/"edges"/case
        run("edge-"+case,"summarize",["--input",source,"--targets",source/"targets.txt"])
    if fingerprints(fixture) != original:
        raise ValueError("Original mock BAMs, indexes or reference files changed")
    record = dict(jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(), jar_bytes=jar.stat().st_size, commands=calls,
                  source_files=original, source_unchanged=True)
    (dest / "runs.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    main()
