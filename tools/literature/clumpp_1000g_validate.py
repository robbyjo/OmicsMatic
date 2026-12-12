"""Cross-check CLUMPP's labeled and unlabeled outputs on published 1000 Genomes Q matrices."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import re
import subprocess
from collections import defaultdict
from pathlib import Path

TOL = 1e-10


def matrix(path):
    return [list(map(float, line.split())) for line in path.read_text().splitlines()]


def normalized(row):
    total = sum(row)
    return [x / total for x in row]


def permutations(path, labels, k):
    result = {name: [None] * k for name in labels}
    with path.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            target, original = int(row["aligned_column"]) - 1, int(row["original_column"]) - 1
            name = row["run"]
            if not 0 <= target < k or result[name][target] is not None:
                raise ValueError(f"Invalid aligned column in {path}")
            result[name][target] = original
    if any(set(perm) != set(range(k)) for perm in result.values()):
        raise ValueError(f"Incomplete column permutation in {path}")
    return result


def max_difference(first, second):
    if len(first) != len(second) or any(len(x) != len(y) for x, y in zip(first, second)):
        raise ValueError("Coefficient matrices differ in size")
    return max(abs(a - b) for x, y in zip(first, second) for a, b in zip(x, y))


def similarity(a, b, metric):
    n, k = len(a), len(a[0])
    squared = math.fsum((x - y) ** 2 for row, other in zip(a, b) for x, y in zip(row, other))
    if metric == "g-prime":
        denominator = math.sqrt(2 * n)
    else:
        uniform = 1 / k
        va = math.fsum((x - uniform) ** 2 for row in a for x in row)
        vb = math.fsum((x - uniform) ** 2 for row in b for x in row)
        denominator = (va * vb) ** 0.25
    return 1 - math.sqrt(squared) / denominator


def objective(directory):
    for line in (directory / "manifest.yaml").read_text(encoding="utf-8").splitlines():
        found = re.fullmatch(r"mean_pairwise_similarity:\s*([\d.+Ee-]+)\s*", line)
        if found:
            return float(found.group(1))
    raise ValueError(f"No CLUMPP objective in {directory}")


def exact_two_columns(raw, metric):
    import statistics
    pairs = {}
    for i, j in itertools.combinations(range(len(raw)), 2):
        pairs[i, j] = (similarity(raw[i], raw[j], metric),
                       similarity(raw[i], [row[::-1] for row in raw[j]], metric))
    scores = []
    for tails in itertools.product((0, 1), repeat=len(raw) - 1):
        use = (0, *tails)
        scores.append(statistics.mean(options[use[i] ^ use[j]] for (i, j), options in pairs.items()))
    return max(scores), len(scores)


def verify(directory, raw, labels, metric, check_aligned):
    k, n = len(raw[0][0]), len(raw[0])
    maps = permutations(directory / "permutations.tsv", labels, k)
    aligned = [[[row[j] for j in maps[name]] for row in source] for source, name in zip(raw, labels)]
    expected = [[math.fsum(values) / len(labels) for values in zip(*rows)] for rows in zip(*aligned)]
    consensus = matrix(directory / "consensus.Q")
    difference = max_difference(expected, consensus)
    if check_aligned:
        for i, a in enumerate(aligned, 1):
            difference = max(difference, max_difference(a, matrix(directory / "aligned" / f"run-{i}.Q")))
    pairs = {(labels[i], labels[j]): similarity(aligned[i], aligned[j], metric)
             for i, j in itertools.combinations(range(len(raw)), 2)}
    with (directory / "pairwise.tsv").open(newline="") as handle:
        seen = {(r["first_run"], r["second_run"]): float(r["similarity"]) for r in csv.DictReader(handle, delimiter="\t")}
    if set(seen) != set(pairs):
        raise ValueError(f"Pairwise run names differ in {directory}")
    pair_error = max(abs(seen[p] - score) for p, score in pairs.items())
    if pair_error > (TOL if check_aligned else 0.0000500001):
        raise ValueError(f"Pairwise scores differ in {directory}: {pair_error}")
    printed_error = None
    if not check_aligned:
        printed = [[float(x) for x in row.split(":", 1)[1].split()[:k]]
                   for row in (directory / "original.mean").read_text().splitlines() if row.strip()]
        printed_error = max_difference(expected, printed)
        if printed_error > 0.0000500001:
            raise ValueError(f"Original printed individual means differ at four decimals in {directory}: {printed_error}")
    score = math.fsum(pairs.values()) / len(pairs)
    if difference > TOL or abs(score - objective(directory)) > TOL:
        raise ValueError(f"Memberships or objective differ in {directory}: {difference}, {score}")
    # Express every result in the first input file's original column coordinates.
    idx = [maps[labels[0]].index(j) for j in range(k)]
    canonical = {name: [mapping[j] for j in idx] for name, mapping in maps.items()}
    return canonical, [[row[j] for j in idx] for row in consensus], score, difference, pair_error, printed_error


def run_case(args, name, files, method, metric):
    dest = args.out / name
    dest.mkdir()
    labels = [run for run, _ in files]
    sources = [matrix(path) for _, path in files]
    deviations = [abs(math.fsum(row) - 1.0) for source in sources for row in source]
    raw = [[normalized(row) for row in source] for source in sources]
    manifest = dest / "runs.tsv"
    manifest.write_text("run\tq\n" + "".join(f"{run}\t{path.resolve()}\n" for run, path in files), encoding="utf-8")
    values = []
    for engine in ("align", "run-original"):
        d = dest / engine
        cmd = [args.java, "-jar", str(args.jar), "clumpp", engine, "--runs", str(manifest),
               "--out", str(d), "--method", method, "--metric", metric]
        if engine == "run-original":
            cmd += ["--executable", str(args.executable)]
        if method != "full-search":
            cmd += ["--orders", "1"]
        result = subprocess.run(cmd + ["--no-config", "--no-log"], capture_output=True, text=True)
        if result.returncode:
            raise ValueError(f"{name}/{engine} exit {result.returncode}: {result.stderr[-900:]}")
        values.append(verify(d, raw, labels, metric, engine == "align"))
    (p, mean, score, native_error, native_pair_error, _), (op, other, oscore, original_error, original_pair_error, printed_error) = values
    diff = max_difference(mean, other)
    changed = sum(sum(a != b for a, b in zip(p[key], op[key])) for key in p)
    if changed or diff > TOL or abs(score - oscore) > TOL:
        raise ValueError(f"{name}: original and native alignments differ ({changed} labels, {diff} consensus, {score-oscore} objective)")
    k, n = len(raw[0][0]), len(raw[0])
    record = dict(method=method, metric=metric, k=k, individuals=n, replicates=len(files), coefficient_values=n*k*len(files),
                  rows_with_sum_error_above_1e_minus_12=sum(v > 1e-12 for v in deviations),
                  max_source_row_sum_error=max(deviations), aligned_label_disagreements=changed, max_native_coefficient_error=native_error,
                  max_original_consensus_error=original_error, max_original_printed_mean_error=printed_error,
                  max_native_pairwise_error=native_pair_error, max_original_printed_pairwise_error=original_pair_error, max_between_engine_consensus_error=diff,
                  native_mean_similarity=score, original_mean_similarity=oscore,
                  reported_native_objective=objective(dest / "align"), reported_original_objective=objective(dest / "run-original"),
                  replicate_pairs=len(files)*(len(files)-1)//2)
    if method == "full-search" and k == 2:
        optimum, count = exact_two_columns(raw, metric)
        if abs(optimum - score) > TOL:
            raise ValueError("FullSearch differs from independent exhaustive enumeration")
        record.update(independent_exact_score=optimum, exact_configurations=count)
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    by_k = defaultdict(list)
    for line in (args.source / "pong_filemap").read_text().splitlines():
        run, k, q = line.split("\t")
        by_k[int(k)].append((run, args.source / q))
    if set(by_k) != set(range(2, 9)) or any(len(rows) != 8 for rows in by_k.values()):
        raise ValueError("Expected eight published replicate runs for each K from 2 to 8")
    records = {}
    for k, files in sorted(by_k.items()):
        records[f"mapped-k{k}"] = run_case(args, f"mapped-k{k}", files, "large-k-greedy", "g-prime")
    extra = sorted((args.source / "data").glob("run*/*.9.Q"))
    if len(extra) != 3:
        raise ValueError("Expected three additional K=9 Q matrices outside pong_filemap")
    records["unmapped-k9"] = run_case(args, "unmapped-k9", [(p.parent.name,p) for p in extra], "large-k-greedy", "g-prime")
    records["exact-k2"] = run_case(args, "exact-k2", by_k[2], "full-search", "g")
    records["greedy-five-k3"] = run_case(args, "greedy-five-k3", by_k[3][:5], "greedy", "g")
    q = dict(dataset="1000 Genomes Phase 3 public pong example", revision="bd5f65a9904cabfff7cbeddaecd72875f1b2e5b2",
             jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(), original_executable_sha256=hashlib.sha256(args.executable.read_bytes()).hexdigest(),
             source_rows_have_individual_ids=False, tolerance=TOL, cases=records)
    (args.out / "summary.json").write_text(json.dumps(q, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
