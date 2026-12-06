"""Compare a packaged Java caller against MPI-EVA snpADCall 0.3.11.

The caller output and the observational genotypes remain in the supplied private directory.
Only aggregate checks and the software release and producer identities are exported.
"""
import argparse
from collections import Counter
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import random
import subprocess


def digest(path):
    h = sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def prepared(directory):
    """Exercise four reference nucleotides, N, all ten genotypes, both strands and profile-specific errors."""
    rows = []
    bases = "ACGT"
    for profile, scale in [(0, 1.0), (1, 1.8), (2, 0.3)]:
        for i, src in enumerate(bases):
            probabilities = [0.004 * (1 + ((i + j) % 4)) * scale for j in range(4)]
            if src == "C":
                probabilities[3] = 0.09 * scale
            probabilities[i] = 1.0 - sum(p for j, p in enumerate(probabilities) if j != i)
            rows.extend(f"{profile}\t{src}\t{alt}\t{p:.17g}" for alt, p in zip(bases, probabilities))
    for a, b in itertools.product(bases, repeat=2):
        rows.append(f"255\t{a}\t{b}\t{int(a == b)}")
    errors = directory / "errors.txt"
    errors.write_text("\n".join(rows) + "\n")
    rng = random.Random(14113)
    sites = directory / "observations.snpAD"
    with sites.open("w") as handle:
        idx = 0
        for ref, (a, b), profile in itertools.product(bases + "N", itertools.combinations_with_replacement(bases, 2), range(3)):
            idx += 1
            obs = [f"{allele}:{strand}:{profile}" for allele, strand in [(a, "+"), (b, "-")] * 9]
            print("demo", idx, ref, *obs, sep="\t", file=handle)
        for i in range(100):
            seq = [f"{rng.choice(bases)}:{rng.choice('+-')}:{rng.randrange(3)}" for _ in range(rng.randrange(1, 60))]
            print("demo", idx+i+1, rng.choice(bases), *seq, sep="\t", file=handle)
        print("demo", 251, "A", "A:+:255", sep="\t", file=handle)
        print("demo", 252, "G", sep="\t", file=handle)
    priors = directory / "priors.txt"
    priors.write_text(".25,.235,.21,.20,.01,.025,.015,.015,.025,.015\n")
    return sites, errors, priors


def commands(args, inputs, normal, original, direct_options, java_options, expected=(0, 0)):
    sites, errors, priors = inputs
    orig = [str(args.original), "--name", "Control", "--priors", str(priors), "--error", str(errors),
            *direct_options, str(sites)]
    native = [args.java, "-jar", str(args.jar), "snpad", "call", "--input", str(sites), "--priors", str(priors),
              "--errors", str(errors), "--name", "Control", *java_options, "--out", str(normal)]
    with original.open("xb") as out, original.with_suffix(".original.log").open("xb") as err:
        a = subprocess.run(orig, stdout=out, stderr=err).returncode
    with normal.with_suffix(".native.log").open("xb") as log:
        b = subprocess.run(native, stdout=log, stderr=subprocess.STDOUT).returncode
    if (a, b) != expected:
        raise ValueError(f"{normal.name} expected {expected} but original/Java returned {a}/{b}. See private logs.")
    return a, b


def compare(files, logarithms):
    a, b = files
    counts = Counter()
    genotype_counts = Counter()
    largest_pp_error = 0.0
    with a.open() as source, b.open() as native:
        for x, y in itertools.zip_longest(source, native):
            if x is None or y is None:
                raise ValueError("Original and packaged VCF lengths differ.")
            if x.startswith("#"):
                assert x == y
                counts["header_lines"] += 1
                continue
            u, v = x.rstrip().split("\t"), y.rstrip().split("\t")
            if len(u) != 10 or u[:-1] != v[:-1]:
                raise ValueError(f"VCF site fields differ at private row {counts['sites']+1}")
            counts["sites"] += 1
            counts["exact_complete_rows"] += x == y
            fields = u[8].split(":")
            o, n = u[-1].split(":"), v[-1].split(":")
            assert len(fields) == len(o) == len(n)
            for key, oq, nq in zip(fields, o, n):
                if key == "PP" and logarithms:
                    p = list(map(float, oq.split(",")))
                    q = list(map(float, nq.split(",")))
                    assert len(p) == len(q) == 10
                    for true, actual in zip(p, q):
                        if true == actual:
                            continue
                        if not math.isclose(true, actual, rel_tol=2e-5, abs_tol=1e-12):
                            raise ValueError(f"Natural-log PP discrepancy at private row {counts['sites']}")
                        largest_pp_error = max(largest_pp_error, abs(true - actual))
                elif oq != nq:
                    raise ValueError(f"{key} mismatch at private VCF row {counts['sites']}.")
            counts["observations"] += int(o[fields.index("DP")])
            counts["phred_or_log_posterior_values"] += 10
            counts["likelihood_values"] += 10 if "GL" in fields else 0
            genotype_counts[o[0]] += 1
    return dict(**counts, genotype_codes=dict(genotype_counts), all_nonlog_fields_exact=True,
                all_log_posteriors_within_tolerance=True, max_absolute_log_pp_difference=largest_pp_error,
                completely_byte_identical=digest(a) == digest(b))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "original", "sites", "errors", "priors", "work", "receipt"):
        ap.add_argument("--"+name, type=Path, required=True)
    ap.add_argument("--java", default="java")
    ap.add_argument("--zero-prior-replacement", type=float)
    args = ap.parse_args()
    assert subprocess.check_output([args.original, "--version"], text=True).strip() == "snpAD 0.3.11"
    args.work.mkdir(parents=True, exist_ok=False)
    cases = {}
    for label, inputs in (("synthetic", prepared(args.work)), ("vindija", (args.sites, args.errors, args.priors))):
        scenarios = [("standard", [], []), ("reference_bias", ["--refbias", ".13"], ["--ref-bias", ".13"]),
                     ("gl", ["--gl"], ["--gl", "true"]), ("log_posterior", ["--pplog"], ["--pplog", "true"])]
        if label == "vindija" and args.zero_prior_replacement:
            for _, direct, java in scenarios:
                direct.extend(["--set_zero_priors", str(args.zero_prior_replacement)])
                java.extend(["--set-zero-priors", str(args.zero_prior_replacement)])
        cases[label] = {}
        for key, orig, opts in scenarios:
            stem = label+"-"+key
            o, n = args.work/(stem+".vcf"), args.work/stem
            commands(args, inputs, n, o, orig, opts)
            cases[label][key] = compare((o, n/"calls.vcf"), key == "log_posterior")
    synthetic = args.work / "observations.snpAD", args.work / "errors.txt", args.work / "priors.txt"
    zero = args.work / "zero-priors.txt"
    zero.write_text(".25,.235,.21,.20,.01,.025,.015,.015,.025,0\n")
    o, n = args.work/"zero.vcf", args.work/"zero"
    commands(args, (*synthetic[:2], zero), n, o, [], [], (1, 2))
    assert not (n/"calls.vcf").exists()
    o, n = args.work/"replaced.vcf", args.work/"replaced"
    commands(args, (*synthetic[:2], zero), n, o, ["--set_zero_priors", ".015"], ["--set-zero-priors", ".015"])
    replaced = compare((o, n/"calls.vcf"), False)
    assert replaced["completely_byte_identical"]
    impossible = args.work/"impossible.snpAD"
    impossible.write_text("test\t1\tC\tA:+:255\tC:+:255\tG:+:255\n")
    o, n = args.work/"impossible.vcf", args.work/"impossible"
    commands(args, (impossible, *synthetic[1:]), n, o, [], [], (0, 2))
    assert o.read_text().splitlines()[-1].split("\t")[5] == "9223372036854775808" and not (n/"calls.vcf").exists()
    result = dict(status="PASS", jar_sha256=digest(args.jar), original_version="0.3.11",
                  source_archive_sha256="9f068b5bfccd5f10b579d57ef56336e60e504b8304564d8808e9ca7b5802d371",
                  original_binary_sha256=digest(args.original), cases=cases, zero_prior_original_exit=1,
                  zero_prior_native_exit=2, replaced_zero_priors=replaced, all_impossible_original_exit=0,
                  all_impossible_original_qual="9223372036854775808", all_impossible_native_exit=2,
                  all_impossible_native_vcf_published=False)
    args.receipt.write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
