#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged SuSiE calibration to independent susieR individual fits."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import random
import shutil
import subprocess

N, P = 120, 20
HEADERS = {
    "permutations.tsv": "type phenotype_id order",
    "pip.tsv": "arm type phenotype_id variant_id pip",
    "sets.tsv": "arm type phenotype_id cs_id variant_id pip",
    "summary.tsv": "arm type phenotypes with_signal num_cs frac_signal",
    "fisher.tsv": "original_eqtl original_pcqtl shuffled_eqtl shuffled_pcqtl odds_ratio p_two_sided",
}


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, header, data):
    with path.open("x", encoding="utf8", newline="") as out:
        table = csv.writer(out, delimiter="\t", lineterminator="\n")
        table.writerow(header)
        table.writerows(data)


def read(folder, name):
    with (folder/name).open(encoding="utf8", newline="") as src:
        table = csv.DictReader(src, delimiter="\t")
        check(table.fieldnames == HEADERS[name].split(), f"Wrong header in {name}")
        data = list(table)
    check(all(None not in r and None not in r.values() for r in data), f"Width mismatch in {name}")
    return data


def fixture(root):
    rng = random.Random(73091)
    samples = [f"s{i+1}" for i in range(N)]
    roster = []
    keys = set()
    for cluster in ("A", "B"):
        # Each cluster has a different design. Two SNPs are in complete LD so
        # counting every CS membership as a separate signal would be incorrect.
        variants = [f"{cluster}_v{i+1}" for i in range(P)]
        freq = [0.22 + 0.24*rng.random() for _ in variants]
        x = []
        for _ in samples:
            row = [sum(rng.random() < f for _ in range(2)) for f in freq]
            row[1] = row[0]
            x.append(row)
        design = f"design_{cluster}.tsv"
        write(root/design, ["sample_id", *variants], ([s, *r] for s, r in zip(samples, x, strict=True)))
        for kind, tag, effects in [
            ("eqtl", "gene1", [(0, 1.8), (4, -1.5)]),
            ("eqtl", "gene2", [] if cluster == "A" else [(8, 1.7)]),
            ("pcqtl", "pc1", [(0, 1.9)]),
            ("pcqtl", "pc2", [] if cluster == "B" else [(3, -1.8), (13, 1.3)]),
        ]:
            trait = f"{cluster}_{tag}"
            y = [rng.gauss(0, 1) + sum(r[j]*b for j, b in effects) for r in x]
            values = [(s, format(v, ".17g")) for s, v in zip(samples, y, strict=True)]
            write(root/(trait+".tsv"), ["sample_id", "value"], values)
            roster.append([kind, trait, cluster, design, trait+".tsv"])
            keys.add((kind, trait))
    header = "type phenotype_id cluster_id design phenotype".split()
    write(root/"roster.tsv", header, roster)
    write(root/"mismatched.tsv", ["sample_id", "value"], reversed(values))
    write(root/"bad.tsv", header, [*roster[:-1], [*roster[-1][:-1], "mismatched.tsv"]])
    return keys


def run(root, command, expected=0):
    environment = os.environ.copy()
    for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
        environment[key] = "1"
    p = subprocess.run([str(a) for a in command], cwd=root, env=environment,
                       capture_output=True, timeout=600)
    if p.returncode != expected:
        raise RuntimeError(f"Expected {expected}, got {p.returncode}: "
                           f"{p.stdout[-800:]!r} {p.stderr[-1200:]!r}")


def keyed(data, fields, name):
    result = {tuple(row[k] for k in fields): row for row in data}
    check(len(result) == len(data), f"Duplicate identity in {name}")
    return result


def compare(root, traits):
    fit = root/"fit"
    ref = root/"reference"
    maximum = 0.
    for name in ("pip.tsv", "sets.tsv"):
        fields = HEADERS[name].split()[:-1]
        actual = keyed(read(fit, name), fields, name)
        target = keyed(read(ref, name), fields, name)
        check(set(actual) == set(target), f"Different identifiers or membership in {name}")
        for key, row in target.items():
            a, b = float(actual[key]["pip"]), float(row["pip"])
            check(0 <= a <= 1 and 0 <= b <= 1, f"Invalid PIP at {key}")
            check(abs(a-b) <= 1e-9, f"Different PIP at {key}: {a} vs {b}")
            maximum = max(maximum, abs(a-b))
        if name == "pip.tsv":
            pip_count = len(actual)
            check(pip_count == 2 * P * len(traits), "Expected a PIP for every arm, phenotype and variant")
        else:
            members = len(actual)
            sets = len({key[:-1] for key in target})
            check(members > sets > 0, "Lost the multi-member credible set control")

    fields = ("arm", "type")
    observed = keyed(read(fit, "summary.tsv"), fields, "summary")
    reference = keyed(read(ref, "summary.tsv"), fields, "reference summary")
    check(len(observed) == 4 and set(observed) == set(reference), "Summary groups")
    summary = []
    for key, row in reference.items():
        got = observed[key]
        for col in ("phenotypes", "with_signal", "num_cs"):
            check(int(got[col]) == int(row[col]), f"Wrong {col} at {key}")
        check(int(got["phenotypes"]) == len(traits)//2, f"Missing zero-set phenotypes at {key}")
        check(abs(float(got["frac_signal"])-float(row["frac_signal"])) < 1e-14, f"Wrong fraction at {key}")
        summary.append(got)
    check(sum(int(r["num_cs"]) for r in summary) == sets, "Wrong total credible set count")
    check(any(int(r["num_cs"]) > int(r["with_signal"]) for r in summary), "Missing multiple-signal control")
    check(any(int(r["with_signal"]) < int(r["phenotypes"]) for r in summary), "Missing null control")

    a, = read(fit, "fisher.tsv")
    b, = read(ref, "fisher.tsv")
    for k in HEADERS["fisher.tsv"].split()[:4]:
        check(int(a[k]) == int(b[k]), "Fisher table mismatch for "+k)
    ratio, expected = float(a["odds_ratio"]), float(b["odds_ratio"])
    check((math.isnan(ratio) and math.isnan(expected)) or math.isclose(ratio, expected, rel_tol=1e-12),
          "Wrong sample odds ratio")
    p_error = abs(float(a["p_two_sided"])-float(b["p_two_sided"]))
    check(p_error <= 1e-12, "Wrong two-sided Fisher p-value")
    return dict(pip_rows=pip_count, max_abs_pip_error=maximum, credible_sets=sets, membership_rows=members,
                summary=summary, fisher=a, abs_fisher_p_error=p_error)


def verify(root, java, jar, rscript, libraries):
    traits = fixture(root)

    def analyze(dest, roster="roster.tsv", runtime=rscript, code=0):
        run(root, [java, "-jar", jar, "susie-tools", "calibrate", "--phenotypes", roster, "--seed", 234,
                   "--rscript", runtime, "--r-libraries", libraries, "--out", dest], code)
        folder = root/dest
        status = json.loads((folder/"analysis-status.json").read_text(encoding="utf8"))
        check(status["exit_code"] == code, "Recorded exit code for "+dest)
        if code:
            check((folder/"WARNINGS.md").read_text(encoding="utf8").strip(), "Missing required actions")
            check(all(not (folder/f).exists() for f in HEADERS), "Partial calibration tables after "+dest)

    analyze("fit")
    orders = read(root/"fit", "permutations.tsv")
    check(set(keyed(orders, ("type", "phenotype_id"), "permutations")) == traits, "Wrong permutation roster")
    expected = list(range(1, N+1))
    for row in orders:
        order = [int(x) for x in row["order"].split(",")]
        check(sorted(order) == expected and order != expected, "Not a complete nonidentity permutation")
    check(len({r["order"] for r in orders}) == len(traits), "Identical permutations for different phenotypes")
    reference = Path(__file__).resolve().with_name("reference.R")
    run(root, [rscript, "--vanilla", reference, libraries])
    report = compare(root, traits)
    hashes = {name: sha(root/"fit"/name) for name in HEADERS}
    analyze("repeat")
    check(hashes == {name: sha(root/"repeat"/name) for name in HEADERS}, "Seeded rerun differs")
    analyze("absent", runtime=root/"missing-Rscript", code=3)
    analyze("bad", roster="bad.tsv", code=2)
    # The numeric prefix is valid. Truncation by readLines would let the fit pass.
    trait = (root/"A_gene1.tsv").read_bytes().splitlines(keepends=True)
    trait[1] = trait[1].rstrip(b"\n")+b"\x002\n"
    (root/"corrupt.tsv").write_bytes(b"".join(trait))
    (root/"nul-input.tsv").write_bytes(
        (root/"roster.tsv").read_bytes().replace(b"A_gene1.tsv", b"corrupt.tsv"))
    analyze("corrupt", roster="nul-input.tsv", code=2)
    return dict(status="PASS", samples=N, variants_per_cluster=P, clusters=2, phenotypes=len(traits),
                permutations=len(orders), models=2*len(traits), outputs=hashes, repeat_identical=True,
                missing_runtime_exit=3, invalid_order_exit=2, embedded_nul_exit=2, **report)


def executable(path):
    resolved = shutil.which(path)
    check(resolved is not None, "Supply a runnable executable: "+path)
    return Path(resolved).resolve(strict=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "r-libraries", "work", "out"):
        parser.add_argument("--"+key, required=True)
    args = parser.parse_args()
    directory = Path(args.work).resolve()
    out = Path(args.out).absolute()
    check(not out.exists(), "Supply a fresh output report")
    libs = args.r_libraries.split(os.pathsep)
    check(all(libs) and all(Path(item).is_dir() for item in libs), "Check the supplied library directories")
    libraries = os.pathsep.join(str(Path(item).resolve(strict=True)) for item in libs)
    directory.mkdir(parents=True, exist_ok=False)
    result = verify(directory, executable(args.java), Path(args.jar).resolve(strict=True),
                    executable(args.rscript), libraries)
    with out.open("x", encoding="utf8", newline="\n") as dest:
        json.dump(result, dest, sort_keys=True, ensure_ascii=False, indent=2, allow_nan=False)
        dest.write("\n")


if __name__ == "__main__":
    main()
