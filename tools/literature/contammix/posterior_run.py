"""Compare the original or native sampler to the exact posterior on private human M/N controls.

Prepare the selection with posterior_oracle.py. Give each engine a new output directory.
The aggregate report includes only technical agreement statistics.
"""
import argparse
import os
import subprocess
from decimal import Decimal, localcontext
from pathlib import Path
import posterior_oracle as exact

PROFILES = [
    ("one-default", "one-alternative.mn", "0.1", 41021),
    ("two-default", "two-alternatives.mn", "0.1", 41022),
    ("two-alternate-prior", "two-alternatives.mn", "2", 41023),
]
CHAINS = 3
ITERATIONS = 20000


def run(args):
    engine = "original" if args.rscript else "java"
    args.out.mkdir(mode=0o700)
    scripts = Path(__file__).resolve().parent
    rows = []
    for profile, matrix, alpha, seed in PROFILES:
        mn = (args.selection / matrix).resolve(strict=True)
        case = args.out / profile
        case.mkdir(mode=0o700)
        if args.jar:
            results = case / "run"
            trace = results / "trace.tsv"
            cmd = [args.java, "-Xmx1g", "-jar", args.jar, "contammix", "estimate",
                   "--mn", mn, "--out", results, "--iterations", str(ITERATIONS),
                   "--chains", str(CHAINS), "--alpha", alpha, "--seed", str(seed),
                   "--record-all", "true"]
        else:
            trace = case / "trace.tsv"
            cmd = [args.rscript, "--vanilla", scripts / "posterior_original.R", mn, trace,
                   str(CHAINS), str(ITERATIONS), alpha, str(seed)]
        with (case / "console.log").open("xb") as log:
            process = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT)
        if process.returncode:
            raise RuntimeError(f"{engine} returned {process.returncode} for {profile}. See private console.log")
        with localcontext() as context:
            context.prec = 64
            report = exact.evaluate(mn, trace, Decimal(alpha), CHAINS, ITERATIONS)
        exact.create_json(case / "diagnostics.json", report)
        checks = {k:v["within_bound"] for k,v in report["comparisons"].items()}
        rows.append(dict(profile=profile, engine=engine, candidate_templates=report["templates"]-1,
                         input_reads=report["reads"], alpha=alpha, seed=seed, chains=CHAINS,
                         iterations_per_chain=ITERATIONS, likelihoods_checked=report["trace_rows"],
                         maximum_scaled_log_likelihood_error=report["maximum_scaled_log_likelihood_error"],
                         posterior_tests_passed=checks, status=report["status"]))
    record = dict(status="PASS" if all(r["status"] == "PASS" for r in rows) else "PARTIAL",
                  technical_profiles=rows, executor=engine,
                  verifier_sha256={name:exact.sha(scripts/name) for name in
                                   ("posterior_run.py","posterior_oracle.py","posterior_original.R")})
    if args.jar:
        record["jar_sha256"] = exact.sha(args.jar)
    else:
        # Both upstream tags have the same DESCRIPTION version.
        expr = ('for (f in c("libs/contamMix.so","R/contamMix.rdb","exec/estimate.R",'
                '"exec/sam2mn.pl")) cat(normalizePath(system.file(f,package="contamMix"),'
                'mustWork=TRUE),"\\n",sep="")')
        src = subprocess.check_output([args.rscript,"--vanilla","-e",expr],text=True)
        paths = [Path(f) for f in src.splitlines()]
        if len(paths) != 4:
            raise ValueError("Could not identify all four installed package components")
        record["installed_source_sha256"] = {f.name:exact.sha(f) for f in paths}
        record["r_version"] = subprocess.check_output([args.rscript,"--version"],text=True,
                                                       stderr=subprocess.STDOUT).strip()
    exact.create_json(args.out / "aggregate.json", record)
    print(engine, record["status"], sum(r["likelihoods_checked"] for r in rows), "likelihoods verified")
    return 0 if record["status"] == "PASS" else 2


if __name__ == "__main__":
    os.umask(0o077)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--selection", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    engine = p.add_mutually_exclusive_group(required=True)
    engine.add_argument("--rscript",type=Path)
    engine.add_argument("--jar",type=Path)
    p.add_argument("--java",default="java")
    raise SystemExit(run(p.parse_args()))
