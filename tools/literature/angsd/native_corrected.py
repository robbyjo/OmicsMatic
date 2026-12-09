"""Rerun the qualified human benchmark profiles after changing the ANGSD likelihood arithmetic."""
import argparse
import csv
import fcntl
from contextlib import ExitStack
import json
import os
import shutil
import subprocess
from pathlib import Path

from native_compare import compare_number, sha

CASES = ("HG00096", "NA12889", "alt-seed", "full-jack", "high-depth", "measured-mix",
         "skip-method1-ml", "stable-mix", "transversions")
METRICS = ("MoM", "SE_MoM", "ML", "SE_ML")
SOURCE = Path("/tmp/omicsmatic-angsd-original-20261208")
BASELINE = Path("/tmp/omicsmatic-angsd-native-20261208")
SCRATCH = Path("/tmp/omicsmatic-angsd-corrected-profiles-20261209")
PRIVATE = Path.home() / ".local/share/omicsmatic/angsd/native-verification/corrected-profiles"


def write_new(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write("\n")


def inventory():
    files = {}
    for path in SCRATCH.rglob("*"):
        info = path.lstat()
        if path.is_symlink() or path.resolve() != path or info.st_uid != os.getuid() or info.st_dev != SCRATCH.stat().st_dev:
            raise RuntimeError("Unexpected path in private benchmark stage")
        if path.is_file():
            if info.st_nlink != 1:
                raise RuntimeError("Unexpected hard link in benchmark stage")
            relative = path.relative_to(SCRATCH)
            tables = {"analysis-status.json", "manifest.yaml", "sites.tsv", "results.tsv", "selected-counts.tsv", "WARNINGS.md"}
            log = len(relative.parts) == 1 and relative.name.endswith(".log") and relative.name[:-4] in CASES
            table = len(relative.parts) == 2 and relative.parts[0] in CASES and relative.name in tables
            if not (log or table):
                raise RuntimeError("Unexpected benchmark output file")
            files[relative.as_posix()] = [info.st_size, sha(path)]
        elif not path.is_dir():
            raise RuntimeError("Unexpected special file")
    return files


def compare(jar, expected):
    if sha(jar) != expected:
        raise ValueError("Corrected package checksum differs")
    historic = json.loads((PRIVATE.parent / "detailed-comparisons.json").read_bytes())
    cases = historic["cases"]
    if set(cases) != set(CASES):
        raise ValueError("Published benchmark profile set differs")
    inputs = {}
    for root in (SOURCE, BASELINE):
        for pattern in ("*.icnts.gz", "HapMapChrX.gz"):
            for path in root.rglob(pattern):
                if path.is_file():
                    inputs.setdefault(sha(path), path)
    SCRATCH.mkdir(mode=0o700)
    results = {}
    for name in CASES:
        older = BASELINE / "final" / name
        record = json.loads((older / "comparison.json").read_bytes())
        if record != cases[name] or record["status"] != "PASS":
            raise ValueError("Baseline replay metadata differ from retained private record")
        out = SCRATCH / name
        args = ["java", "-Xmx2g", "-jar", str(jar), "angsd", "estimate", "--counts", str(inputs[record["counts_sha256"]]),
                "--hapmap", str(inputs[record["panel_sha256"]]), "--write-counts", "true", "--threads", "2", "--out", str(out)]
        for opt, field in (("start", "start"), ("end", "end"), ("min-depth", "min_depth"), ("max-depth", "max_depth"),
                           ("min-maf", "min_maf"), ("seed", "seed"), ("max-jackknife", "jackknife_limit"),
                           ("skip-transitions", "skip_transitions"), ("skip-method1-ml", "skip_method1_ml")):
            args.extend(["--" + opt, str(record[field]).lower()])
        with (SCRATCH / (name + ".log")).open("xb") as stream:
            subprocess.run(args, stdout=stream, stderr=subprocess.STDOUT, check=True)
        for table in ("sites.tsv", "selected-counts.tsv"):
            if sha(out / table) != sha(older / "native" / table):
                raise ValueError("Selected sites or counts changed")
        with (out / "results.tsv").open() as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        values = {(r["method"], r["likelihood"], m): r[m] for r in rows for m in METRICS}
        fields = []
        for old in record["all_four_estimator_rows"]:
            key = (old["method"], old["likelihood"], old["metric"])
            value = values[key]
            agree, _ = compare_number(float(value), old["source_display"])
            fields.append({"method": key[0], "likelihood": key[1], "metric": key[2], "native": value,
                           "source_display": old["source_display"], "agrees": agree})
        if len(fields) != 16 or len(values) != 16:
            raise ValueError("Expected four metrics for each of four fitted models")
        results[name] = fields
    PRIVATE.mkdir(mode=0o700)
    detail = PRIVATE / "fitted-fields.json"
    write_new(detail, results)
    if json.loads(detail.read_bytes()) != results:
        raise RuntimeError("Retained numerical evidence differs")
    matches = sum(item["agrees"] for fields in results.values() for item in fields)
    summary = dict(status="PASS" if matches == 144 else "PARTIAL", package_sha256=expected,
                   profiles=len(CASES), fitted_fields_compared=144, fitted_fields_within_original_display_tolerance=matches,
                   byte_identical_site_tables=9, byte_identical_selected_count_tables=9,
                   baseline_package_sha256=historic["jar_sha256"], private_details_sha256=sha(detail),
                   recovery="The authorized host retains fitted-fields.json in ~/.local/share/omicsmatic/angsd/native-verification/corrected-profiles. Use the original native-verification and pinned references for baseline inputs and comparison settings.")
    write_new(PRIVATE / "comparison.json", summary)
    write_new(PRIVATE / "inventory.json", inventory())
    print(json.dumps(summary, allow_nan=False))
    return matches == 144


def retire(commit, digest):
    report = PRIVATE / "comparison.json"
    if not (len(commit) == 40 and all(ch in "0123456789abcdef" for ch in commit) and sha(report) == digest):
        raise ValueError("Publication binding differs")
    summary = json.loads(report.read_bytes())
    if sha(PRIVATE / "fitted-fields.json") != summary["private_details_sha256"]:
        raise ValueError("Private measurements differ")
    if SCRATCH.resolve() != SCRATCH or SCRATCH.is_mount() or SCRATCH.stat().st_uid != os.getuid():
        raise RuntimeError("Unexpected scratch root")
    entries = {c for name in CASES for c in (name, name + ".log")}
    if {p.name for p in SCRATCH.iterdir()} != entries or inventory() != json.loads((PRIVATE / "inventory.json").read_bytes()):
        raise RuntimeError("Scratch inventory changed")
    for proc in Path("/proc").glob("[0-9]*"):
        try:
            if proc.name == str(os.getpid()) or proc.stat().st_uid != os.getuid():
                continue
            if str(SCRATCH).encode() in (proc / "cmdline").read_bytes():
                raise RuntimeError("A process references the benchmark stage")
            links = [proc / "cwd", proc / "exe"]
            try:
                links.extend((proc / "fd").iterdir())
            except PermissionError:
                pass  # Non-dumpable processes still participate in the kernel file-lease check below.
        except FileNotFoundError:
            continue
        for link in links:
            try:
                target = os.readlink(link)
            except (FileNotFoundError, PermissionError):
                continue
            if target == str(SCRATCH) or target.startswith(str(SCRATCH) + "/"):
                raise RuntimeError("Benchmark stage is in use")
    logical = sum(p.stat().st_size for p in SCRATCH.rglob("*") if p.is_file())
    allocated = sum(p.stat().st_blocks * 512 for p in [SCRATCH, *SCRATCH.rglob("*")])
    with ExitStack() as stack:
        # The kernel refuses a write lease when any other process has the file open,
        # including processes whose descriptors are hidden by procfs.
        for path in SCRATCH.rglob("*"):
            if path.is_file():
                file = stack.enter_context(path.open("rb"))
                fcntl.fcntl(file, fcntl.F_SETLEASE, fcntl.F_WRLCK)
        before = shutil.disk_usage(SCRATCH).free
        shutil.rmtree(SCRATCH)
    after = shutil.disk_usage(SCRATCH.parent).free
    write_new(PRIVATE / "cleanup.json", dict(status="PASS", published_commit=commit, removed=str(SCRATCH),
              logical_bytes=logical, allocated_bytes=allocated, free_before=before, free_after=after,
              measured_free_change_bytes=after-before, recovery=summary["recovery"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    run = actions.add_parser("compare")
    run.add_argument("--jar", required=True, type=Path)
    run.add_argument("--sha256", required=True)
    clean = actions.add_parser("retire")
    clean.add_argument("--commit", required=True)
    clean.add_argument("--public-sha256", required=True)
    args = parser.parse_args()
    if args.action == "compare":
        raise SystemExit(0 if compare(args.jar, args.sha256) else 2)
    retire(args.commit, args.public_sha256)
