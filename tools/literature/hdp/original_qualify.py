"""Replay the full private HDP original-software qualification and export aggregate checks."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess

REV = "c78989b537a3b1c677a10df6c23725dca10bdac5"
CASES = {"denovo": ("de_novo", "denovo"), "prior": ("prior_conditioned", "prior"),
         "precomputed": ("mut_example_multi", "published/mut_example_multi"),
         "lung": ("luad_multi", "official-lung"), "single": ("one_original_chain", "single")}
SCRIPTS = Path(__file__).resolve().parent


def read_tsv(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("--work", type=Path, required=True)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--rscript", type=Path, required=True)
    p.add_argument("--r-library", type=Path, required=True)
    p.add_argument("--legacy-rscript", type=Path, required=True)
    p.add_argument("--legacy-library", type=Path, required=True)
    p.add_argument("--collect-existing", action="store_true",
                   help="Collect checked evidence from the same producer's retained run")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    w = a.work.resolve()
    jar = a.jar.resolve()
    if a.out.exists():
        raise FileExistsError(a.out)
    current = a.rscript.resolve(), a.r_library.resolve()
    legacy = a.legacy_rscript.absolute(), a.legacy_library.resolve()
    fit_options = ["--burnin", "15", "--draws", "6", "--space", "4", "--cpiter", "2", "--initial-clusters", "6"]

    def run(argv, env, log, expected=0):
        with (w / (log + ".log")).open("xb") as stream:
            proc = subprocess.run(list(map(str, argv)), cwd=w, env=env, stdout=stream, stderr=subprocess.STDOUT)
        if proc.returncode != expected:
            raise RuntimeError(f"{log} exit {proc.returncode}, expected {expected}; inspect its log")
        if expected:
            (w / (log + ".exit")).write_text(f"{expected}\n")

    def env_for(runtime):
        return dict(os.environ, OPENBLAS_NUM_THREADS="1", R_LIBS_USER=str(runtime[1]),
                    PATH=str(runtime[0].parent) + os.pathsep + os.environ["PATH"])

    def r(runtime, script, args, log):
        run([runtime[0], "--vanilla", SCRIPTS / script, *args], env_for(runtime), log)

    def packed(runtime, mode, label, args, expected=0):
        dest = w / ("pack-" + label)
        run(["java", "-jar", jar, "hdp", mode, *args, "--rscript", runtime[0], "--r-library", runtime[1],
             "--out", dest], env_for(runtime), "pack-" + label, expected)

    def counts(d):
        return ["--counts", d / "counts.tsv", "--nodes", d / "nodes.tsv", "--chains", d / "chains.tsv"]

    def sides(d):
        return ["--categories", d / "categories.tsv", "--nodes", d / "names.tsv"]

    def prior_args(d, matrix):
        return [*counts(d), "--priors", matrix, "--prior-pseudocount", "5", "--prior-seed", "123", *fit_options]

    def check(stem, text):
        if text not in (w / (stem + ".log")).read_text():
            raise ValueError(f"Missing observed control in {stem}")

    if not a.collect_existing:
        w.mkdir(parents=True, exist_ok=False)
        for k, (case, dirname) in CASES.items():
            d = w / dirname
            rt = legacy if k == "prior" else current
            r(rt, "original_fit.R", [case, d], "direct-" + k)
            if k == "prior":
                packed(rt, "fit-original", k, prior_args(d, d / "priors.tsv"))
            elif k == "denovo":
                packed(rt, "fit-original", k, counts(d) + fit_options)
            else:
                packed(rt, "extract-original", k, ["--posterior", d / "input.rds", *sides(d)])
            mode = "fit" if k in ("denovo", "prior") else "extract"
            r(rt, "original_compare.R", [d, w / ("pack-" + k), mode, w / f"compare-{k}.tsv"], "compare-" + k)
        edge = w / "edges"
        d = w / "denovo"
        r(current, "original_boundaries.R", [edge], "edges")
        packed(current, "sample-original", "state-sampled", ["--state", edge / "real-heldout.rds", *sides(d),
               "--chains", d / "chains.tsv", *fit_options])
        packed(current, "extract-original", "state-extract", ["--posterior", w / "pack-state-sampled/posterior.rds", *sides(d)])
        r(current, "original_compare.R", [d, w / "pack-state-extract", "extract", w / "compare-state.tsv"], "compare-state")
        packed(current, "sample-original", "equal", ["--counts", edge / "equal-counts.tsv", "--nodes", edge / "equal-nodes.tsv",
               "--chains", edge / "equal-chains.tsv", "--burnin", "3", "--draws", "3", "--space", "2", "--initial-clusters", "2"])
        packed(current, "extract-original", "mismatched", ["--posterior", edge / "mismatched.rds", *sides(d)], 2)
        pdir = w / "prior"
        packed(current, "fit-original", "prior-r4", prior_args(pdir, pdir / "priors.tsv"), 3)
        for mode in ("state", "equal", "prior"):
            r(legacy if mode == "prior" else current, "original_edge_checks.R", [mode, w],
              "check-" + ("equal-prior" if mode == "prior" else mode))
        packed(legacy, "fit-original", "prior-equal", prior_args(pdir, edge / "prior-equal.tsv"), 2)
    cases = {}
    for key in (*CASES, "state"):
        rows = read_tsv(w / f"compare-{key}.tsv")
        metrics = {row["metric"]: (float(row["value"]) if "error" in row["metric"] else int(row["value"]))
                   for row in rows}
        assert metrics["draws"] > 0 and metrics["category_tensor_entries"] > 0 and metrics["dp_tensor_entries"] > 0
        cases[key] = metrics
    check("pack-single", "single posterior sampling chain")
    check("check-state", "exact saved histories and observations")
    check("check-equal", "8 observations preserved in each chain")
    check("check-equal-prior", "Original stored 2 of 10")
    for key, code, message in (("mismatched", 2, "same DP hierarchy"), ("prior-r4", 3, "R 4.1 or earlier"),
                               ("prior-equal", 2, "rounded")):
        assert int((w / f"pack-{key}.exit").read_text()) == code
        check("pack-" + key, message)
    edge = read_tsv(w / "edges/original-equal-outcome.tsv")[0]
    boundaries = {"naive_equal_data": {k: int(v) for k,v in edge.items()}, "packaged_equal_items_per_chain": 8,
                  "sample_original_full_histories_and_observations_equal": True, "single_chain_warning": True,
                  "mismatched_saved_chains_exit": 2, "current_R_fresh_prior_exit": 3,
                  "equal_rounded_prior_intended": 10, "equal_rounded_prior_stored_by_source": 2,
                  "equal_rounded_prior_guard_exit": 2}
    result = {"status":"PASS", "jar_sha256":digest(jar), "original_revision": REV, "version":"0.1.5",
              "cases":cases, "boundaries":boundaries,
              "comparison":"All retained post-clustering count values, ordered labels, proportions, valid draws, means, 95% HPD, chain settings, concentrations, cluster counts and iteration log densities.",
              "scope":"Fresh runs have short controlled chains for software comparison. Published examples replay complete archived posterior draws. No new scientific scores transferred."}
    a.out.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
