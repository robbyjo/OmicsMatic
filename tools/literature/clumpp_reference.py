"""Compare both packaged CLUMPP engines on Stanford's two complete demonstration datasets."""
import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import zipfile
from pathlib import Path

ARCHIVE_URL = "https://rosenberglab.stanford.edu/software/CLUMPP_Windows.1.1.2b.zip"
ARCHIVE_SHA = "0a1e807b153476729c7364f03be7fa1c7cbb8522dd2d2faa9bbbd75490f80248"
WINDOWS_SHA = "172d7ac3e1cae57c3bbbfe9945f866b177241f9be54a6768abe21501f8f10f3a"
LINUX_SHA = "8769bac1f6682e7a6b77c1662460ec1abd4822b7f8ab58a3572288c819f3f548"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def prepare(archive, work, name):
    prefix = "CLUMPP_Windows.1.1.2/example/" + name + "/" + name
    with zipfile.ZipFile(archive) as z:
        member = prefix + (".popfile" if name == "arabid" else ".indfile")
        body = z.read(member)
        parameters = {}
        for line in z.read(prefix + ".paramfile").decode().splitlines():
            values = line.partition("#")[0].split()
            if len(values) == 2:
                parameters[values[0]] = values[1]
    rows, runs, k = (int(parameters[key]) for key in ("C", "R", "K"))
    lines = [line for line in body.decode().splitlines() if line.strip()]
    if len(lines) != rows * runs:
        raise ValueError("Incorrect author fixture dimensions")
    data = work / name
    data.mkdir()
    (data / "source-data.txt").write_bytes(body)
    samples = []
    weights = []
    deviations = 0
    max_change = 0
    with (data / "runs.tsv").open("w", newline="\n") as manifest:
        manifest.write("run\tq\tsamples\n")
        for r in range(runs):
            label = "run-" + str(r + 1)
            with (data / (label + ".Q")).open("w", newline="\n") as matrix:
                for i in range(rows):
                    fields, values = lines[r * rows + i].split(":")
                    tokens = values.split()
                    sample = fields.split()[0]
                    if r == 0:
                        samples.append(sample)
                    elif sample != samples[i]:
                        raise ValueError("Author example row identifiers differ")
                    if name == "arabid":
                        size = int(tokens.pop())
                        if r == 0:
                            weights.append(size)
                        elif weights[i] != size:
                            raise ValueError("Population size differs between runs")
                    if len(tokens) != k:
                        raise ValueError("Incorrect Q row width")
                    difference = abs(sum(map(float, tokens)) - 1)
                    deviations += difference > 1e-12
                    max_change = max(max_change, difference)
                    matrix.write("\t".join(tokens) + "\n")
            manifest.write(f"{label}\t{label}.Q\tsamples.tsv\n")
    (data / "samples.tsv").write_text("\n".join(samples) + "\n", newline="\n")
    if weights:
        (data / "weights.txt").write_text("\n".join(map(str, weights)) + "\n", newline="\n")
    return data, dict(example=name, member=member, member_sha256=hashlib.sha256(body).hexdigest(), rows=rows,
                      clusters=k, runs=runs, nonunit_membership_rows=deviations, largest_row_sum_deviation=max_change,
                      effective_sample_size=sum(weights) if weights else rows)


def invoke(java, jar, operation, options, output, timeout):
    args = [str(java), "-jar", str(jar), "clumpp", operation, *options, "--out", str(output), "--no-config", "--no-log"]
    result = subprocess.run(args, capture_output=True, text=True, timeout=timeout)
    if result.returncode:
        raise RuntimeError(f"{operation} exited {result.returncode} in {output.name}: {result.stderr[-1500:]}")


def read_matrix(path):
    with path.open() as stream:
        return [list(map(float, line.split())) for line in stream if line.strip()]


def error(left, right):
    if len(left) != len(right) or any(len(a) != len(b) for a, b in zip(left, right)):
        raise ValueError("Q dimensions differ")
    return max(abs(x - y) for a, b in zip(left, right) for x, y in zip(a, b))


def read_tsv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def objective(output):
    manifest = (output / "manifest.yaml").read_text()
    found = re.search(r"(?m)^\s*mean_pairwise_similarity:\s*([+.\-eE\d]+)", manifest)
    if found is None:
        raise ValueError("No packaged objective")
    return float(found.group(1))


def run_case(java, jar, executable, work, data, info, method, metric, timeout):
    label = "-".join((info["example"], method, metric))
    args = ["--runs", str(data / "runs.tsv"), "--method", method, "--metric", metric]
    if method != "full-search":
        args += ["--orders", "1"]
    if (data / "weights.txt").exists():
        args += ["--weights", str(data / "weights.txt")]
    native, original = (work / (label + "-" + x) for x in ("native", "original"))
    invoke(java, jar, "run-original", args + ["--executable", str(executable)], original, timeout)
    invoke(java, jar, "align", args, native, timeout)
    # Keep the author's original metadata columns for a direct executable comparison.
    direct = work / (label + "-direct")
    direct.mkdir()
    shutil.copyfile(data / "source-data.txt", direct / "input.txt")
    shutil.copyfile(original / "paramfile", direct / "paramfile")
    if (original / "orders.txt").is_file():
        shutil.copyfile(original / "orders.txt", direct / "orders.txt")
    with (direct / "stdout.txt").open("wb") as log:
        proc = subprocess.run([str(executable), "paramfile"], cwd=direct, input=b"\n",
                              stdout=log, stderr=subprocess.STDOUT, timeout=timeout)
    if proc.returncode:
        raise ValueError(f"Direct original program failed for {label}. Inspect stdout.txt")
    def result_text(path):
        return path.read_text().split("The highest value of ", 1)[1].split("The program finished in", 1)[0].strip()
    if result_text(original / "original.misc") != result_text(direct / "original.misc"):
        raise ValueError(f"Original metadata and normalized adapter metadata give different results for {label}")
    source_perms = read_tsv(original / "permutations.tsv")
    java_perms = read_tsv(native / "permutations.tsv")
    if len(source_perms) != info["runs"] * info["clusters"] or len(source_perms) != len(java_perms):
        raise ValueError("Incomplete source/native permutations")
    same_perms = sum(a == b for a, b in zip(source_perms, java_perms))
    if same_perms != len(source_perms):
        raise ValueError(f"{label}: only {same_perms}/{len(source_perms)} permutation labels agree")
    if (original / "samples.tsv").read_text().splitlines() != (native / "samples.tsv").read_text().splitlines():
        raise ValueError("Sample order differs")
    consensus = read_matrix(original / "consensus.Q")
    rounded = []
    for line in (original / "original.mean").read_text().splitlines():
        if line.strip():
            rounded.append(list(map(float, line.split(":")[1].split()[:info["clusters"]])))
    round_error = error(rounded, consensus)
    mean_error = error(consensus, read_matrix(native / "consensus.Q"))
    full_error = 0
    for r in range(1, info["runs"] + 1):
        path = Path("aligned") / ("run-" + str(r) + ".Q")
        full_error = max(full_error, error(read_matrix(original / path), read_matrix(native / path)))
    java_score, source_score = objective(native), objective(original)
    if max(mean_error, full_error, abs(java_score - source_score)) > 5e-12 or round_error > 5.01e-5:
        raise ValueError(f"{label}: consensus={mean_error} aligned={full_error} H={java_score-source_score} upstream rounding={round_error}")
    java_pairs = read_tsv(native / "pairwise.tsv")
    original_pairs = read_tsv(original / "pairwise.tsv")
    if len(java_pairs) != len(original_pairs) or len(java_pairs) != math.comb(info["runs"], 2):
        raise ValueError("Incorrect pair count")
    scale = math.sqrt(info["effective_sample_size"] / info["rows"]) if metric == "g-prime" else 1
    pair_error = 0
    for a, b in zip(java_pairs, original_pairs):
        if any(a[key] != b[key] for key in ("first_run", "second_run")):
            raise ValueError("Pairwise comparison keys differ")
        expected = 1 - (1 - float(a["similarity"])) * scale
        pair_error = max(pair_error, abs(expected - float(b["similarity"])))
    if pair_error > 5.01e-5:
        raise ValueError(f"{label}: original four-decimal pairwise differences {pair_error}")
    return dict(example=info["example"], method=method, metric=metric, matched_permutation_labels=same_perms,
                matched_direct_original_report=True, configurations=(math.factorial(info["clusters"]) ** (info["runs"] - 1) if method == "full-search" else 1),
                aligned_memberships=info["runs"] * info["rows"] * info["clusters"],
                consensus_memberships=info["rows"] * info["clusters"], original_objective=source_score,
                native_objective=java_score, max_aligned_error=full_error, max_consensus_error=mean_error,
                max_original_printed_mean_error=round_error, compared_pairwise_similarities=len(java_pairs),
                max_pairwise_printed_error=pair_error, original_pairwise_rows_used_for_g_prime=info["rows"])


def check_diagnostics(java, jar, executable, work):
    manifest = work / "arabid/runs.tsv"
    cases = [
        ("missing-runtime", ["--executable", str(work / "absent-CLUMPP")], 3, "Supply the original CLUMPP executable"),
        ("missing-weights", ["--weights", str(work / "absent-weights")], 3, "population size file"),
        ("bad-metric", ["--metric", "invalid"], 2, "g-prime"),
        ("invalid-order", ["--orders", "0"], 2, "orders"),
    ]
    results = {}
    for name, extra, code, diagnostic in cases:
        output = work / ("control-" + name)
        args = [str(java), "-jar", str(jar), "clumpp", "run-original", "--runs", str(manifest),
                "--out", str(output), *extra, "--no-config", "--no-log"]
        result = subprocess.run(args, capture_output=True, text=True, timeout=60)
        status = json.loads((output / "analysis-status.json").read_text())
        if result.returncode != code or status["exit_code"] != code or diagnostic not in result.stderr:
            raise ValueError(f"{name}: unexpected runtime control {status} {result.stderr}")
        if diagnostic not in (output / "WARNINGS.md").read_text() or (output / "consensus.Q").exists():
            raise ValueError(f"{name}: missing recovery guidance or partial scientific product")
        results[name] = code
    # A fast original process can finish before the launcher could write into an open pipe.
    # This is the same execution path as the small K=2 public P180 Linux analyses.
    small = work / "fast-input"
    small.mkdir()
    (small / "a.Q").write_text("0.9 0.1\n0.1 0.9\n", newline="\n")
    (small / "b.Q").write_text("0.1 0.9\n0.9 0.1\n", newline="\n")
    (small / "runs.tsv").write_text("run\tq\na\ta.Q\nb\tb.Q\n", newline="\n")
    dest = work / "control-fast-original"
    invoke(java, jar, "run-original", ["--executable", str(executable), "--method", "full-search",
            "--metric", "g-prime", "--runs", str(small / "runs.tsv")], dest, 60)
    if objective(dest) != 1 or read_matrix(dest / "consensus.Q") != [[0.9, 0.1], [0.1, 0.9]]:
        raise ValueError("Fast original process did not publish the expected alignment")
    results["fast-original-success"] = 0
    (small / "orders.txt").write_text("2 1\n1 2\n", newline="\n")
    for label, flags in (("all-orders", ["--orders", "all"]), ("fixed-orders", ["--order-file", str(small / "orders.txt")]),
                         ("seeded-orders", ["--orders", "4", "--seed", "23"])):
        output = work / ("control-" + label)
        invoke(java, jar, "run-original", ["--executable", str(executable), "--method", "greedy", "--metric", "g",
               "--runs", str(small / "runs.tsv"), *flags], output, 60)
        if objective(output) != 1 or read_matrix(output / "consensus.Q") != read_matrix(dest / "consensus.Q"):
            raise ValueError("Unexpected alignment for " + label)
        results[label] = 0
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--executable", required=True, type=Path)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--work", required=True, type=Path, help="New validation directory")
    p.add_argument("--timeout", type=int, default=7200)
    args = p.parse_args()
    work = args.work.resolve()
    if sha(args.archive) != ARCHIVE_SHA or sha(args.executable) not in (WINDOWS_SHA, LINUX_SHA):
        raise ValueError("Supply the original author release and original Linux64 or Windows executable")
    work.mkdir(parents=True, exist_ok=False)
    examples, runs = [], []
    for name in ("arabid", "chicken"):
        data, info = prepare(args.archive, work, name)
        examples.append(info)
        for method, metric in ([("full-search", "g-prime"), ("greedy", "g")] if name == "arabid" else
                               [("large-k-greedy", "g-prime"), ("large-k-greedy", "g")]):
            runs.append(run_case(args.java, args.jar.resolve(), args.executable.resolve(), work, data, info,
                                 method, metric, args.timeout))
    report = dict(example_source=ARCHIVE_URL, archive_sha256=ARCHIVE_SHA, executable_sha256=sha(args.executable),
                  jar_sha256=sha(args.jar), examples=examples, comparisons=runs,
                  packaged_controls=check_diagnostics(args.java, args.jar.resolve(), args.executable, work))
    (work / "validation.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", newline="\n")


if __name__ == "__main__":
    main()
