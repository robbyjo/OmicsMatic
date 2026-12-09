"""Compare direct GERMLINE2 v1.0, the packaged adapter and Java on four P078 panels."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


SETTINGS = {
    "default": (1, 1, False),
    "four-cM": (4, 1, False),
    "four-cM-no-gap": (4, 0, False),
    "four-cM-two-gaps": (4, 2, False),
    "four-cM-haploid": (4, 1, True),
}


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def records(path):
    rows = []
    for line in path.read_text().splitlines():
        sid1, sid2, left, right, cm, words, gaps = line.split()
        rows.append(
            (sid1, sid2, int(left), int(right), float(cm), int(words), int(gaps))
        )
    return rows


def execute(command, log):
    with log.open("xb") as stream:
        subprocess.run(
            [str(a) for a in command],
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=True,
            timeout=600,
        )


def run_panel(job):
    directory, name, cfg = job
    cm, gaps, haploid = SETTINGS[name]
    stage = cfg.output / directory.name / name
    stage.mkdir(parents=True)
    inputs = [directory / ("input." + ext) for ext in ("haps", "sample", "map")]
    reference = stage / "direct.match"
    upstream = [cfg.g2, "-m", cm, "-g", gaps] + (["-h"] if haploid else [])
    execute(upstream + inputs + [reference], stage / "direct.log")
    common = [
        "--haps",
        inputs[0],
        "--sample",
        inputs[1],
        "--map",
        inputs[2],
        "--min-cm",
        cm,
        "--gaps",
        gaps,
        "--haploid",
        str(haploid).lower(),
    ]
    reports = {"direct": reference}
    for command in ("call", "original"):
        destination = stage / command
        args = [
            "java",
            "-Xmx800m",
            "-jar",
            cfg.jar,
            "germline2",
            command,
            *common,
            "--out",
            destination,
        ]
        if command == "original":
            args += ["--g2", cfg.g2]
        execute(args, stage / (command + ".log"))
        reports[command] = destination / "segments.match"
    canonical = {key: Counter(records(path)) for key, path in reports.items()}
    direct = canonical["direct"]
    equality = {engine: direct == result for engine, result in canonical.items()}
    diffs = {
        engine: {
            "missing": sum((direct - result).values()),
            "extra": sum((result - direct).values()),
        }
        for engine, result in canonical.items()
        if result != direct
    }
    # C++ and Java may emit distinct row orders or harmless trailing zeros.
    # Parse reported cM as a number, keeping multiplicity, ID order and every other field.
    return {
        "profile": directory.name,
        "setting": name,
        "min_cm": cm,
        "gaps": gaps,
        "haploid": haploid,
        "counts": {
            engine: sum(result.values()) for engine, result in canonical.items()
        },
        "all_seven_fields_equal_as_multisets": equality,
        "discrepancies": diffs,
        "sha256": {engine: sha256(path) for engine, path in reports.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("inputs", "output", "jar", "g2"):
        parser.add_argument(arg, type=lambda p: Path(p).resolve())
    args = parser.parse_args()
    args.output.mkdir()
    panels = sorted(p for p in args.inputs.iterdir() if p.is_dir())
    jobs = [(panel, setting, args) for panel in panels for setting in SETTINGS]
    with ThreadPoolExecutor(max_workers=3) as workers:
        experiments = list(workers.map(run_panel, jobs))
    result = {
        "jar_sha256": sha256(args.jar),
        "g2_sha256": sha256(args.g2),
        "comparison": "Unordered multisets of the seven parsed output fields including cM and multiplicity.",
        "runs": experiments,
    }
    (args.output / "RUNS.json").write_text(json.dumps(result, indent=2) + "\n")
    for r in experiments:
        print(r["profile"], r["setting"], r["counts"], r["discrepancies"])


if __name__ == "__main__":
    main()
