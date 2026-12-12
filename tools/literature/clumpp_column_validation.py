"""Check native LargeKGreedy against the original program on seeded synthetic Q matrices."""
import argparse
import hashlib
import json
import math
import random
import re
import subprocess
from collections import Counter
from pathlib import Path


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def generate(runs, seed):
    rng = random.Random(seed)
    def row():
        values = [rng.expovariate(1) for _ in range(4)]
        total = sum(values)
        return [x / total for x in values]
    return [[row() for _ in range(6)] for _ in range(runs)]


def original(executable, work, q, metric):
    params = {
        "DATATYPE": 1, "INDFILE": "unused", "POPFILE": "q", "OUTFILE": "mean", "MISCFILE": "misc",
        "K": 4, "C": 6, "R": len(q), "M": 3, "W": 0, "S": metric, "GREEDY_OPTION": 3, "REPEATS": 1,
        "PERMUTATIONFILE": "order", "PRINT_PERMUTED_DATA": 0, "PERMUTED_DATAFILE": "data",
        "PRINT_EVERY_PERM": 0, "EVERY_PERMFILE": "perm", "PRINT_RANDOM_INPUTORDER": 0,
        "RANDOM_INPUTORDERFILE": "orders", "OVERRIDE_WARNINGS": 1, "ORDER_BY_RUN": 1,
    }
    (work / "paramfile").write_bytes("".join(f"{k} {v} #\n" for k, v in params.items()).encode("ascii"))
    (work / "order").write_text(" ".join(str(i + 1) for i in range(len(q))) + "\n")
    text = "\n\n".join("\n".join(f"{i + 1}: " + " ".join(map(str, row)) + " 1" for i, row in enumerate(run)) for run in q)
    (work / "q").write_text(text + "\n")
    misc = work / "misc"
    misc.unlink(missing_ok=True)
    result = subprocess.run([str(executable), "paramfile"], cwd=work, input=b"\n" * 4, capture_output=True, timeout=30)
    if result.returncode or not misc.is_file():
        raise ValueError("Original CLUMPP failed: " + result.stdout.decode(errors="replace")[-600:])
    body = misc.read_text()
    match = re.search(r"The highest value of H'? is:\s*(\S+)", body)
    if not match:
        raise ValueError("Missing highest H score")
    lines = body.split("separate rows)", 1)[1].strip().splitlines()[:len(q)]
    return float(match[1]), [[int(v) - 1 for v in line.split()] for line in lines]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--work", required=True, type=Path, help="Fresh temporary output directory")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    exe = args.executable.resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    args.work.mkdir(parents=True, exist_ok=False)
    cases = [(n, seed, generate(n, seed)) for n, count in ((3, 160), (4, 30), (5, 25)) for seed in range(count)]
    stream = [str(len(cases))]
    for n, _, q in cases:
        stream.append(str(n))
        stream.extend(str(value) for run in q for row in run for value in row)
    driver = Path(__file__).with_name("ClumppColumnCheck.java")
    native = subprocess.run([args.java, "-cp", str(jar), str(driver)], input=" ".join(stream), capture_output=True, text=True, timeout=180)
    if native.returncode:
        raise ValueError("Native comparisons failed: " + native.stderr[-600:])
    rows = native.stdout.splitlines()
    if len(rows) != 2 * len(cases):
        raise ValueError("Wrong number of native scores")
    largest_error = 0.0
    checked_columns = 0
    for (n, seed, q), g_rows in zip(cases, zip(rows[::2], rows[1::2])):
        for metric, row in enumerate(g_rows, 1):
            score, perm = original(exe, args.work, q, metric)
            values = row.split()
            native_score = float(values[0])
            native_perm = [[int(x) for x in values[1 + 4 * r:5 + 4 * r]] for r in range(n)]
            if perm != native_perm or not math.isclose(native_score, score, abs_tol=1e-12, rel_tol=0):
                raise ValueError(f"Reference mismatch at R={n}, seed={seed}, metric={metric}")
            largest_error = max(largest_error, abs(native_score - score))
            checked_columns += 3 * (n - 1)
    report = dict(jar_sha256=sha256(jar), original_executable_sha256=sha256(exe),
                  synthetic_matrix_sets_by_replicate_count=dict(sorted(Counter(n for n, _, _ in cases).items())),
                  matched_alignments=len(rows), matched_nonforced_column_choices=checked_columns,
                  maximum_absolute_H_or_H_prime_error=largest_error, absolute_score_tolerance=1e-12,
                  scope="Six synthetic individuals, four clusters, three to five replicate matrices, fixed input order, G and G-prime.")
    with args.out.open("x", encoding="utf8", newline="\n") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
