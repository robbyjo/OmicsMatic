# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare chip-zwart peaks against all 66 P020 narrowPeak files with Python 3.11+."""
import argparse
from collections import Counter, defaultdict
import csv
from decimal import Decimal, InvalidOperation
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile


# https://ftp.ncbi.nlm.nih.gov/geo/series/GSE260nnn/GSE260484/
ARCHIVE = "a13378db59f07124f527e55adbfca5b2a4dcef155c0623d6184c91946f959d8d"
SOFT = "653340cf60f3d2d64c8e49e29d210d10f73f152795e0e6aea854ec87d8ac7688"
CONDITIONS = ("Control", "TMX", "Fasting", "TMXplusFasting")
EXPECTED = dict(files=66, rows=2243503, sum_bp=1973537706, union_bp=1973537706,
                logq_gt_2=2243503, logq_gt_3=2116456, logq_eq_2=0, logq_eq_3=0, logq_unknown=0,
                summit_unknown=0, summit_out_of_bounds=0, repeated_names=0, score_gt_1000=227148)
FIELDS = list(EXPECTED)[1:]


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def sample_files(soft):
    """Match GEO accessions first. The deposited filenames spell cJUN as c-JUN."""
    with gzip.open(soft, "rt", encoding="utf-8") as input_file:
        series, *blocks = input_file.read().split("^SAMPLE = ")
    require("^SERIES = GSE260484\n" in series and "SubSeries of: GSE260486" in series,
            "Unexpected GEO series")
    listed = re.findall(r"^!Series_sample_id = (GSM\d+)$", series, re.M)
    require(len(listed) == len(set(listed)) == len(blocks) == 70, "Expected 70 unique GEO samples")
    names, inputs, samples, titles = set(), set(), set(), set()
    for block in blocks:
        gsm = block.splitlines()[0]
        require(gsm in listed and gsm not in samples, f"Unexpected or duplicate sample {gsm}")
        samples.add(gsm)
        title, = re.findall(r"^!Sample_title = (.+)$", block, re.M)
        require(title not in titles, f"Duplicate title for {gsm}")
        titles.add(title)
        path, = re.findall(r"^!Sample_supplementary_file_\d+ = (.+)$", block, re.M)
        require("q < 0.001, narrowPeak mode" in block, f"{gsm} missing GEO cutoff")
        if title.endswith("_INPUT"):
            require(path == "NONE", f"Unexpected peak file for input {gsm}")
            inputs.add(title)
            continue
        name = path.rsplit("/", 1)[-1]
        title_on_disk = re.escape(title.replace("_cJUN_", "_c-JUN_"))
        require(f"/{gsm}/suppl/" in path and
                re.fullmatch(rf"{gsm}_wz\d+\.{title_on_disk}_chr\.narrowPeak\.gz", name),
                f"{gsm} title and filename disagree")
        names.add(name)
    require(inputs == {f"MCF7_{condition}_INPUT" for condition in CONDITIONS}, "Missing control inputs")
    targets = set()
    for condition in CONDITIONS:
        for mark in ("ER", "H3K27ac", "GR", "cJUN", "PR"):
            n = 6 if condition == "TMXplusFasting" and mark in ("ER", "H3K27ac") else 3
            targets.update(f"MCF7_{condition}_{mark}_Rep{rep}" for rep in range(1, n + 1))
    require(titles == inputs | targets and len(names) == 66, "Unexpected P020 sample groups")
    return names


def coverage(events):
    """Integrate the indicator of positive coverage across sorted endpoints."""
    bp = 0
    for points in events.values():
        last = active = 0
        for pos, change in sorted(points):
            if active > 0:
                bp += pos - last
            active += change
            last = pos
        require(active == 0, "Unbalanced endpoints")
    return bp


def reference(path):
    counts = dict.fromkeys(FIELDS, 0)
    events = defaultdict(list)
    names = Counter()
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for index, line in enumerate(stream, 1):
            chrom, a, b, name, score, strand, signal, p, q, summit = line.rstrip("\r\n").split("\t")
            start, end, score, summit = map(int, (a, b, score, summit))
            signal, p, q = map(Decimal, (signal, p, q))
            require(chrom and name and 0 <= start < end and strand in ("+", "-", ".")
                    and score >= 0 and summit >= -1 and all(x.is_finite() for x in (signal, p, q))
                    and signal >= 0 and (p >= 0 or p == -1) and (q >= 0 or q == -1),
                    f"Invalid peak in {path.name} line {index}")
            counts["rows"] += 1
            counts["sum_bp"] += end - start
            counts["logq_gt_2"] += q > 2
            counts["logq_gt_3"] += q > 3
            counts["logq_eq_2"] += q == 2
            counts["logq_eq_3"] += q == 3
            counts["logq_unknown"] += q == -1
            counts["summit_unknown"] += summit == -1
            counts["summit_out_of_bounds"] += summit >= end - start
            counts["score_gt_1000"] += score > 1000
            if name != ".":
                names[name] += 1
            events[chrom].extend(((start, 1), (end, -1)))
    counts["repeated_names"] = sum(n - 1 for n in names.values())
    counts["union_bp"] = coverage(events)
    return counts


def prepare(archive, names, directory):
    # Never pass archive paths or link entries to an extraction routine.
    expected = {}
    with tarfile.open(archive, mode="r:") as source:
        for item in source:
            name = item.name
            require(item.isfile() and name in names and name not in expected, f"Unexpected member {name}")
            path = directory / name
            with source.extractfile(item) as stream, path.open("xb") as destination:
                shutil.copyfileobj(stream, destination)
            expected[name] = reference(path)
    require(expected.keys() == names, "Archive and GEO sample file sets differ")
    return expected


def compare(output, expected):
    peaks = output / "peaks.tsv"
    with peaks.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows, None) == ["file", *FIELDS], "Unexpected peaks.tsv columns")
        for name in sorted(expected):
            row = next(rows, [])
            require(len(row) == len(FIELDS) + 1 and row[0] == name, f"Expected one sorted row for {name}")
            for field, value in zip(FIELDS, row[1:], strict=True):
                wanted = expected[name][field]
                require(str(wanted) == value, f"{name} {field} expected {wanted}, found {value}")
        require(next(rows, None) is None, "Unexpected extra row in peaks.tsv")
    totals = {"files": len(expected)}
    totals.update({field: sum(r[field] for r in expected.values()) for field in FIELDS})
    require(totals == EXPECTED, f"Independent P020 totals changed. Found {totals}")
    affected = sum(r["logq_gt_2"] != r["logq_gt_3"] for r in expected.values())
    require(affected == 66, "Expected both threshold counts to differ in all 66 files")
    with (output / "summary.tsv").open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows, None) == ["metric", "value"], "Unexpected summary.tsv columns")
        actual = list(rows)
        require(len(actual) == len(totals) and dict(actual) == {k: str(v) for k, v in totals.items()},
                "Summary disagrees with the sum of per-file measurements")
    return dict(peaks_sha256=sha(peaks), totals=totals, files_with_threshold_difference=affected,
                rows_passing_methods_only=totals["logq_gt_2"] - totals["logq_gt_3"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--archive", type=Path, required=True, help="GSE260484_RAW.tar")
    ap.add_argument("--soft", type=Path, required=True, help="GSE260484_family.soft.gz")
    ap.add_argument("--out", type=Path, required=True, help="Fresh JSON receipt path")
    args = ap.parse_args()
    if args.out.exists() or args.out.is_symlink():
        ap.error("Choose a new --out path")
    java = shutil.which(args.java)
    if java is None:
        ap.exit(3, "SKIP3. Supply --java pointing to an installed Java executable or skip.\n")
    for path in (args.jar, args.archive, args.soft):
        if not path.is_file():
            ap.exit(3, f"SKIP3. Supply the missing file {path} or skip.\n")
    require(sha(args.soft) == SOFT and sha(args.archive) == ARCHIVE, "Expected the pinned GSE260484 tar and gzip")
    names = sample_files(args.soft)
    jar_sha = sha(args.jar)
    with tempfile.TemporaryDirectory(prefix="chip-zwart-") as work:
        root = Path(work).resolve()
        inputs, output = root / "samples", root / "checked"
        inputs.mkdir()
        expected = prepare(args.archive, names, inputs)
        command = [Path(java).resolve(), "-jar", args.jar.resolve(), "chip-zwart", "peaks",
                   "--directory", inputs, "--out", output, "--no-config", "--no-log"]
        result = subprocess.run(command, cwd=root, capture_output=True, text=True,
                                encoding="utf-8", errors="replace")
        diagnostics = result.stderr + result.stdout
        if result.returncode == 3:
            ap.exit(3, "SKIP3. Check supplied inputs and Java dependencies.\n" + diagnostics[-1200:] + "\n")
        require(result.returncode == 0, f"CLI exited {result.returncode}. {diagnostics[-1200:]}")
        status = json.loads((output / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["status"] == "completed" and status["exit_code"] == 0, "Incomplete analysis")
        notes = (output / "WARNINGS.md").read_text(encoding="utf-8")
        for marker in ("0.01", "0.001", "post-blacklist", "summit", "without clipping"):
            require(marker in notes, f"Missing warning about {marker}")
        checks = compare(output, expected)
    require(sha(args.jar) == jar_sha and sha(args.soft) == SOFT and sha(args.archive) == ARCHIVE,
            "JAR or input changed during verification")
    receipt = dict(status="verified", study="P020", series="GSE260484", jar_sha256=jar_sha,
                   archive_sha256=ARCHIVE, soft_sha256=SOFT, verifier_sha256=sha(Path(__file__)),
                   sample_records=70, input_controls=4, checked_columns=1 + len(FIELDS),
                   scope="Supplied narrowPeak rows after processing. No re-alignment or peak calling.", **checks)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")
    print(f"Verified all 66 P020 narrowPeak files. See {args.out}")


if __name__ == "__main__":
    try:
        main()
    except (OSError, EOFError, ValueError, KeyError, InvalidOperation, tarfile.TarError) as error:
        print(f"FAIL2. Check the original archive, SOFT metadata, JAR and output path. {error}", file=sys.stderr)
        raise SystemExit(2) from error
