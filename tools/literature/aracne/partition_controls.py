"""Check ARACNe-AP on rank patterns with a known partition and on independent controls.

Run with Python 3, an OmicsMatic JAR and a fresh scratch directory. Only the
printed JSON summary is intended for retention. No human data are required.
"""
import argparse
import csv
import hashlib
import json
import math
import platform
import random
import statistics
import subprocess
from pathlib import Path


def reversed_bits(value, bits):
    return int(format(value, f"0{bits}b")[::-1], 2)


def block_permutation(n, blocks):
    """Keep the broad rank block and balance each block's four subquadrants."""
    width = n // blocks
    return [(i // width) * width + reversed_bits(i % width, width.bit_length() - 1)
            for i in range(n)]


def write_inputs(parent, samples, columns, regulators):
    parent.mkdir()
    expression = parent / "expression.tsv"
    with expression.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene", *(f"S{i+1}" for i in range(samples))])
        for name, values in columns.items():
            if len(values) != samples or len(set(values)) != samples:
                raise ValueError(f"Unexpected length or ties in {name}")
            writer.writerow([name, *values])
    (parent / "regulators.txt").write_text("\n".join(regulators) + "\n", encoding="utf-8")
    return hashlib.sha256(expression.read_bytes()).hexdigest()


def run_inference(java, jar, parent, label, cutoff, dpi):
    output = parent / label
    command = [java, "-jar", str(jar), "aracne-ap", "infer",
               "--expression", str(parent / "expression.tsv"),
               "--regulators", str(parent / "regulators.txt"),
               "--mi-threshold", str(cutoff), "--out", str(output)]
    if not dpi:
        command.append("--no-dpi")
    process = subprocess.run(command, cwd=parent, capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(f"{label} failed with exit {process.returncode}: "
                           f"{process.stdout[-1000:]} {process.stderr[-1000:]}")
    table = output / "network.tsv"
    with table.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if rows.fieldnames != ["Regulator", "Target", "MI"]:
            raise ValueError(f"Unexpected output fields {rows.fieldnames}")
        result = {}
        for row in rows:
            pair = row["Regulator"], row["Target"]
            score = float(row["MI"])
            if pair in result or not math.isfinite(score) or score < 0:
                raise ValueError(f"Invalid output at {pair}")
            result[pair] = score
    return result


def partition_inputs(parent, n):
    columns = {"Reference": list(range(n))}
    blocks = (1, 2, 4, 8)
    for level in blocks:
        columns[f"Block{level}"] = block_permutation(n, level)
    # For level B, each of B occupied cells has mass 1/B, each margin
    # has mass 1/B, and further subdivision is uniform in all four bins.
    # The partition MI therefore sums to ln(B). Discrete pointwise MI
    # of a deterministic permutation is a different statistic.
    groups = ("Calibration", "Heldout")
    draws = 512
    for label, seed in zip(groups, (37527, 84061)):
        rng = random.Random(seed + n)
        for i in range(draws):
            values = list(range(n))
            rng.shuffle(values)
            columns[f"{label}{i}"] = values
    checksum = write_inputs(parent, n, columns, ["Reference"])
    return checksum, blocks, groups, draws, set(columns)


def partition_profile(root, n, java, jar):
    parent = root / f"partitions-{n}"
    expression_sha, blocks, groups, draws, names = partition_inputs(parent, n)
    raw = run_inference(java, jar, parent, "unfiltered", 0, False)
    unexpected = {pair for pair in raw
                  if pair[0] != "Reference" or pair[1] not in names}
    if unexpected:
        raise ValueError("Unexpected regulator or target in control network")
    def score(name):
        # A strict positive threshold may omit exact zeros.
        return raw.get(("Reference", name), 0.0)
    evidence = []
    for level in blocks:
        label = f"Block{level}"
        observed = score(label)
        expected = math.log(level)
        if abs(observed - expected) > 1e-10:
            raise ValueError(f"{n} samples, {level} blocks: {observed} versus {expected}")
        evidence.append({"blocks": level, "expected_nats": expected, "observed_nats": observed})
    calibration, heldout = [[score(f"{label}{i}") for i in range(draws)] for label in groups]
    cutoff = sorted(calibration)[math.ceil(.99 * draws) - 1]
    # Report strict exceedances explicitly even if equal-score pairs occur.
    filtered = run_inference(java, jar, parent, "empirical-cutoff", cutoff, False)
    above = {pair for pair, mi in raw.items() if mi > cutoff + 1e-12}
    below = {pair for pair, mi in raw.items() if mi < cutoff - 1e-12}
    if not above.issubset(filtered) or below.intersection(filtered) or not set(filtered).issubset(raw):
        raise ValueError("Threshold selections disagree with the unfiltered output")
    if any(abs(raw[k]-v) > 1e-12 for k,v in filtered.items()):
        raise ValueError("Thresholding changed a retained score")
    return {"samples": n, "expression_sha256": expression_sha, "rank_partitions": evidence,
            "calibration_permutations": draws, "heldout_permutations": draws,
            "calibration_empirical_q99_nats": cutoff,
            "heldout_strict_exceedances": sum(x > cutoff for x in heldout),
            "heldout_equal_to_cutoff": sum(x == cutoff for x in heldout),
            "heldout_median_nats": statistics.median(heldout),
            "heldout_max_nats": max(heldout),
            "positive_blocks_above_cutoff": sum(row["observed_nats"] > cutoff for row in evidence[1:])}


def chain_profile(root, java, jar):
    n = 1024
    rho = .85
    noise = math.sqrt(1 - rho*rho)
    rng = random.Random(19189)
    x = [rng.gauss(0, 1) for _ in range(n)]
    middle = [rho*v + noise*rng.gauss(0, 1) for v in x]
    y = [rho*v + noise*rng.gauss(0, 1) for v in middle]
    parent = root / "gaussian-chain"
    checksum = write_inputs(parent, n, {"X": x, "M": middle, "Y": y}, ["X", "M"])
    raw = run_inference(java, jar, parent, "unpruned", 0, False)
    pruned = run_inference(java, jar, parent, "pruned", 0, True)
    keys = [("X", "M"), ("M", "Y"), ("X", "Y")]
    if not all(key in raw for key in keys):
        raise ValueError("An expected chain edge is absent before DPI")
    if not raw[keys[2]] < min(raw[key] for key in keys[:2]):
        raise ValueError("The indirect edge is not the weakest in this control")
    if keys[2] in pruned or not all(key in pruned for key in keys[:2]):
        raise ValueError("DPI did not remove just the indirect edge among the three control pairs")
    return {"samples": n, "expression_sha256": checksum, "adjacent_population_rho": rho,
            "adjacent_population_mi_nats": -0.5*math.log1p(-rho**2),
            "indirect_population_mi_nats": -0.5*math.log1p(-rho**4),
            "edges": [{"regulator": a, "target": b, "estimated_nats": raw[(a,b)],
                       "retained_after_dpi": (a,b) in pruned} for a,b in keys]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--scratch", type=Path, required=True)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    root = args.scratch.resolve()
    root.mkdir()
    profiles = [partition_profile(root, n, args.java, jar) for n in (128, 256, 512)]
    chain = chain_profile(root, args.java, jar)
    print(json.dumps({"status":"PASS", "python":platform.python_version(),
                      "package_sha256":hashlib.sha256(jar.read_bytes()).hexdigest(),
                      "generator_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      "profiles":profiles, "gaussian_chain":chain}, indent=2))


if __name__ == "__main__":
    main()
