#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged P209 map generation and tract counting with the pinned author scripts.

Use a Python environment containing pandas, NumPy and SciPy. Only summary.json
is retained. All downloads must match their SHA-256 before any script runs.
"""
import argparse
import csv
from hashlib import sha256
from importlib.metadata import version
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

COMMIT = "bd4af8e1cd0e506116452c1396ddc9d01f56bbad"
BASE = f"https://raw.githubusercontent.com/sdtemple/isweep/{COMMIT}/papers/mult-test-paper/"
PINS = {
    "interpolate-genetic-map.py": "6ce911b051197a1f4293b47bf9631e3ec49fc472ac1d5f9034757cd48df77409",
    "telocut-map.py": "b9e5a3c99311636e8d46052d8e32040ec87c9bb5cfff37c4248c85ca33e090f8",
    "interpolated-ibd.py": "0d8e50afb5225b325a6d3212404058aa07dae2742e6b42eca9f4b6e51c2b134f",
    "uniform.telocut.cM0.02.map": "7a8226bb6d63a50ae9a8971a637dc5a1f49aafce9e60a17292743edd05182a07",
    "uniform.telocut.cM0.05.map": "2eb6418eb8a9792aabd2afc8541927d20c96053ec90d7f8f44d1e792d7e54cac",
    "uniform.telocut.cM0.10.map": "02db313f06f3b050a6c24e42fada17fc6ddfef474c421795995fb530b11a34a9",
}
MAP = ["chrom", "rsid", "cm", "bp"]
COUNTS = ["BPWINDOW", "CMWINDOW", "COUNT"]
LIMITS = {"cm": 1e-12, "bp": 1e-7}

# Synthetic interpolation controls. The two-knot map models the paper's 100-cM
# chromosome at one million bp per cM. It is not an archived source knot file.
UNIFORM = "1\t.\t0\t0\n1\t.\t100\t100000000\n"
IRREGULAR = (
    "chr7\tr3\t3.5\t870\nchr2\tr5\t15\t3020\nchr7\tr1\t0\t10\n"
    "chr2\tr4\t10\t410\nchr7\tr2\t1.25\t185\nchr2\tr6\t11\t777\nchr7\tr7\t7\t1290\n"
)
# Synthetic tracts on released positions. Include a shared boundary, a point,
# identical tracts, a reversed segment and a position with a fractional bp.
SEGMENTS = [(2020000, 2040000), (2040000, 2080000), (2040000, 2040000),
            (2020000, 2040000), (2100000, 2000000), (46079999, 46080001)]


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def download(work):
    for name, expected in PINS.items():
        with urlopen(BASE + name, timeout=60) as response:
            data = response.read(1 << 20)
        if sha256(data).hexdigest() != expected:
            raise ValueError(f"Unexpected source hash for {name}. Check the pinned release.")
        (work / name).write_bytes(data)


def execute(*args):
    subprocess.run([str(value) for value in args], check=True, stdout=subprocess.DEVNULL, timeout=180)


def read(path, header):
    with path.open(encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t")
        if next(table, None) != header:
            raise ValueError(f"Unexpected TSV header in {path.name}")
        rows = list(table)
    if any(len(row) != len(header) for row in rows):
        raise ValueError(f"Malformed TSV rows in {path.name}")
    return rows


def compare(name, java_path, other_path, header):
    java = read(java_path, header)
    other = read(other_path, header)
    if len(java) != len(other):
        raise ValueError(f"{name}: row count differs, Java {len(java)} vs reference {len(other)}")
    largest = {"cm": 0.0, "bp": 0.0}
    numeric_changes = {"cm": 0, "bp": 0}
    spelling_changes = {"cm": 0, "bp": 0}
    for i, (a, b) in enumerate(zip(java, other), 1):
        if header == MAP:
            if a[:2] != b[:2] or a[1] != ".":
                raise ValueError(f"{name}: chromosome or rsid differs at row {i}")
            columns = (("cm", 2), ("bp", 3))
        else:
            if int(a[2]) < 1 or int(a[2]) != int(b[2]):
                raise ValueError(f"{name}: positive integer count differs at row {i}")
            columns = (("cm", 1), ("bp", 0))
        for key, j in columns:
            delta = abs(float(a[j]) - float(b[j]))
            if not math.isfinite(delta) or delta > LIMITS[key]:
                raise ValueError(f"{name}: row {i} {key} differs, Java {a[j]} vs reference {b[j]}")
            largest[key] = max(largest[key], delta)
            numeric_changes[key] += int(delta != 0)
            spelling_changes[key] += int(a[j] != b[j])
    return dict(rows=len(java), max_abs=largest, numeric_differences=numeric_changes,
                text_differences=spelling_changes, java_sha256=digest(java_path),
                reference_sha256=digest(other_path))


def maps(work, command, name, data, step, comparisons, sizes=None):
    knots = work / (name + ".tsv")
    knots.write_bytes(data.encode("ascii"))
    author = work / (name + "-author.tsv")
    cropped = work / (name + "-author-cut.tsv")
    execute(sys.executable, "-B", work / "interpolate-genetic-map.py", knots, step, author)
    execute(sys.executable, "-B", work / "telocut-map.py", author, cropped, "2")
    for suffix, reference, options in (("raw", author, []), ("cut", cropped, ["--telocut", "2"])):
        key = f"{name}_{suffix}"
        out = work / key
        execute(*command, "pandas-tables", "interpolate", "--map", knots, "--step", step,
                *options, "--out", out, "--no-config", "--no-log")
        product = out / "map.tsv"
        record = compare(key, product, reference, MAP)
        record.update(step_cm=step, telocut_cm=2 if options else None, input_sha256=digest(knots))
        comparisons[key] = record
        if sizes is not None:
            if record["rows"] != sizes[bool(options)]:
                raise ValueError(f"Unexpected {key} cardinality")
            if options:
                released = work / f"uniform.telocut.cM{step}.map"
                comparisons[key + "_vs_release"] = compare(key, product, released, MAP)
        elif [*dict.fromkeys(row[0] for row in read(product, MAP))] != ["chr7", "chr2"]:
            raise ValueError(f"{key}: first-seen chromosome order changed")


def counts(work, command, comparisons):
    segments = work / "segments.tsv"
    text = "Id1\tId2\tStart\tEnd\n" + "".join(
        f"{2*i}\t{2*i+1}\t{start}\t{end}\n" for i, (start, end) in enumerate(SEGMENTS))
    segments.write_bytes(text.encode("ascii"))
    released = work / "uniform.telocut.cM0.02.map"
    positions = read(released, MAP)
    repeated = work / "repeated.tsv"
    with repeated.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(MAP)
        writer.writerows(positions[i] for i in (1, -1, 3, 0, 1, 2))
    for name, grid in (("counts_release", released), ("counts_repeated", repeated)):
        out = work / name
        original = work / (name + "-author.tsv")
        execute(sys.executable, "-B", work / "interpolated-ibd.py", segments, grid, original, "2", "3")
        execute(*command, "tskibd", "count-grid", "--segments", segments, "--map", grid,
                "--out", out, "--no-config", "--no-log")
        product = out / "counts.tsv"
        record = compare(name, product, original, COUNTS)
        points = read(grid, MAP)
        expected = []
        for _, _, cm, bp in points:
            value = sum(start <= float(bp) <= end for start, end in SEGMENTS)
            if value:
                expected.append([bp, cm, str(value)])
        if not expected or read(product, COUNTS) != expected or len(expected) == len(points):
            raise ValueError(f"{name}: mismatch in retained coordinates, order, inclusive counts or zero omission")
        record.update(grid_sha256=digest(grid), segments_sha256=digest(segments),
                      grid_rows=len(points), omitted_zero_counts=len(points) - len(expected),
                      sum_counts=sum(int(row[2]) for row in expected))
        comparisons[name] = record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    jar_hash = digest(jar)
    command = [args.java, "-jar", jar]
    args.out.mkdir(parents=True, exist_ok=False)
    comparisons = {}
    with TemporaryDirectory(dir=args.out.resolve()) as tmp:
        work = Path(tmp)
        download(work)
        for step, sizes in (("0.02", (4998, 4798)), ("0.05", (1998, 1918)), ("0.10", (999, 959))):
            maps(work, command, "uniform_" + step, UNIFORM, step, comparisons, sizes)
        maps(work, command, "nonuniform", IRREGULAR, "0.25", comparisons)
        counts(work, command, comparisons)
    if digest(jar) != jar_hash:
        raise ValueError("The JAR changed during verification")
    maximum = {unit: max(row["max_abs"][unit] for row in comparisons.values()) for unit in LIMITS}
    summary = {
        "status": "PASS",
        "jar_sha256": jar_hash,
        "verifier_sha256": digest(Path(__file__)),
        "source_commit": COMMIT,
        "source_base_url": BASE,
        "source_files": PINS,
        "python": sys.version.split()[0],
        "packages": {name: version(name) for name in ("numpy", "pandas", "scipy")},
        "absolute_limits": LIMITS,
        "max_abs_bp_difference": maximum["bp"],
        "max_abs_cm_difference": maximum["cm"],
        "comparisons": comparisons,
        "notes": [
            "Both knot sets and the tract rows are synthetic controls. The three trimmed maps are published files.",
            "Untrimmed maps are compared with the authors' interpolation script. Trimmed uniform maps are also compared with the released grids.",
            "The separate telocut script rereads rounded TSV fields in pandas. Java trims the interpolated doubles directly.",
            "Floating-point spelling and parser rounding may differ. Numeric differences and field text differences are counted separately for each comparison.",
            "Both count-grid checks require exact integer counts, retained positions and ordering. An independent inclusive check also verifies the original printed coordinates and omitted zero-count positions in Java.",
        ],
    }
    with (args.out / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
