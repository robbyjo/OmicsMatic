#!/usr/bin/env python3
"""Replay public CC-GWAS tables, current packaged methods and direct CCGWAS 0.1.0."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parents[1]
STUDY_KEY = "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765"
METHOD_KEY = "2cd42834410afc1884df6a393f25e5ddb1e0b12f0881c3548e552ff0d8e6218c"
REVISION = "ce9764da946189623a0164f156ad119773bc32f5"


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def load(path):
    return json.loads(path.read_bytes())


def lead_check(folder):
    ref = rows(folder / "tables/published-leads.tsv")
    values = rows(folder / "java/contrasts.tsv")
    original = rows(folder / "r/effects.tsv")
    require(len(ref) == len(values) == len(original) == 412, "Check the P035 lead count")
    metrics = {}
    for test in ("OLS", "Exact"):
        err = []
        delta = []
        rounding = []
        for source, native, stock in zip(ref, values, original):
            for key in ("pair", "SNP"):
                require(source[key] == native[key] == stock[key], "Lead order or identity differs")
            require(native[test + "_se"] == native[test + "_pval"] == "NA", "Unexpected uncertainty")
            point = float(native[test + "_beta"])
            err.append(abs(point - float(stock[test + "_beta"])))
            delta.append(abs(point - float(source["recalculated_" + test])))
            diff = abs(point - float(source["published_" + test]))
            bound = float(source[test + "_rounding_bound"])
            require(diff <= bound + 1e-16, f"{test} differs at workbook row {source['excel_row']}")
            rounding.append(diff)
        require(all(v < 1e-15 for v in err + delta), f"Numerical disagreement for {test}")
        metrics[test] = dict(verified=len(err), max_java_vs_r=max(err), max_java_vs_python=max(delta),
                             max_java_vs_printed=max(rounding))
    distance = rows(folder / "r/fst.tsv")
    residuals = [abs(float(v["Fst_at_m_10000"]) - float(v["inferred_m"]) * float(v["Fst"]) / 10000)
                 for v in distance]
    require(len(residuals) == 78 and all(v < 1e-15 for v in residuals), "Distance calculation differs")
    workbook = load(folder / "tables/workbook-results.json")
    intervals = workbook["position_based_union"]
    require(workbook["threshold_test"]["joint_pass"] == 412 and
            intervals["count"] == intervals["distinct_unions_hit"] == 109,
            "Check lead thresholds and independent loci")
    return dict(effects=metrics, fst_pairs=len(residuals), fst_max_abs_error_at_m_10000=max(residuals),
                loci=intervals, omitted_lead_keys=len(workbook["keys_41_absent_in_42"]),
                thresholds=workbook["threshold_test"], distance=workbook["table43"])


def verify(args):
    require(__debug__ and not os.environ.get("PYTHONOPTIMIZE"), "Run Python without optimization")
    jar = args.jar.resolve()
    checksum = sha(jar)
    require(checksum == args.jar_sha256, "Check the packaged JAR checksum")
    require(sha(args.study) == STUDY_KEY, "Restore the unmodified P035 supplementary workbook")
    require(sha(args.method) == METHOD_KEY, "Restore the CC-GWAS method workbook")
    lib = args.r_library.resolve()
    fixtures = args.fixtures.resolve()
    rscript = shutil.which(args.rscript)
    require(rscript and lib.is_dir(), "Install the documented Rscript and private library")
    folder = args.out.resolve()
    folder.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, R_DATATABLE_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    python = [sys.executable, "-B"]
    java = ["java", "-jar", jar, "ccgwas", "contrast"]
    no_log = ["--no-log", "--no-config"]

    def run(tag, command, code=0):
        log = folder / (tag + ".log")
        with log.open("xb") as stream:
            p = subprocess.run(command, env=env, cwd=folder, stdout=stream, stderr=subprocess.STDOUT)
        require(p.returncode == code, f"{tag} returned {p.returncode}, expected {code}. See {log}")

    def script(name):
        return SCRIPTS / ("ccgwas_" + name)

    run("tables", python + [script("p035_study.py"), "--workbook", args.study.resolve(), "--out", "tables"])
    run("contrast", java + ["--input", "tables/contrast-input.tsv", "--out", "java"] + no_log)
    run("expression", [rscript, "--vanilla", script("p035_study_original.R"), lib, "tables", "r"])
    study = lead_check(folder)
    broken = folder / "malformed.tsv"
    broken.write_text("SNP\tpair\nrs1\tA_B\n", encoding="utf-8")
    for name, path, code in (("missing", folder / "absent.tsv", 3), ("invalid", broken, 2)):
        run(name, java + ["--input", path, "--out", name] + no_log, code)
        require(not (folder / name / "contrasts.tsv").exists(), "Unexpected table for " + name)
        require(load(folder / name / "analysis-status.json")["exit_code"] == code, "Review " + name)
    run("method", python + [script("method_reference.py"), args.method.resolve(), jar, "method",
                            "--jar-sha256", checksum])
    method = load(folder / "method/summary.json")
    require(max(method["maximum_native_python_difference"].values()) < 1e-15, "Check S13 effects")
    run("adapter", python + [script("original_controls.py"), "--jar", jar, "--rscript", rscript,
                             "--r-library", lib, "--stage", "adapter", "--fixtures", fixtures,
                             "--receipt", "adapter.json"] + (["--fetch-fixture"] if args.fetch_fixture else []))
    run("native", python + [script("native_controls.py"), "--work", "native", "--original-fixtures", fixtures,
                            "--jar", jar, "--r-library", lib, "--rscript", rscript, "--receipt", "native.json"])
    adapter = load(folder / "adapter.json")
    native = load(folder / "native.json")
    require(adapter["source_commit"] == native["original_commit"] == REVISION, "Restore the specified revision")
    require(all(r["jar_sha256"] == checksum for r in [adapter, native, method]), "JAR checksum changed")
    require(sha(jar) == checksum and len(adapter["cases"]) == 4 and len(native["cases"]) == 5,
            "Check executable and control counts")
    # The deposited teaching table used the 2020 README. These deliberately reversed
    # bounds and earlier counts only apply to this historical fixture.
    sys.path.insert(0, str(SCRIPTS))
    from ccgwas_original_controls import A, B, PARAMS, compare_deposit, params_text
    old = dict(PARAMS, K_B1B0_high=.005, K_B1B0_low=.02, N_B1=4819, N_A0=20352)
    (folder / "deposit.tsv").write_text(params_text(old), encoding="utf-8")
    run("deposit", ["java", "-jar", jar, "ccgwas", "analyze-original", "--rscript", rscript,
                    "--r-library", lib, "--a", fixtures / A, "--b", fixtures / B,
                    "--parameters", "deposit.tsv", "--save-all", "true", "--out", "deposit"] + no_log)
    deposit = compare_deposit(folder / "deposit/result.results.ALL.gz", fixtures / "test.out.results.gz")
    require(deposit["matched_cells"] == 230 and adapter["historical_example"]["matched_cells"] == 153,
            "Inspect differences between historical and newer teaching parameters")
    require(not any(method["outside_printed_rounding_bounds"].values()), "S13 exceeds printed precision")
    result = dict(historical_parameters=deposit, jar_sha256=checksum, checker=sha(Path(__file__)), methods=REVISION,
                  study_workbook=STUDY_KEY, method_workbook=METHOD_KEY, study=study,
                  contrast_diagnostics=dict(missing=3, invalid=2), adapter=adapter, native=native, method=method)
    (folder / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print("Verified 412 P035 leads, 313 method leads and nine comparison cases")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "study", "method", "r-library", "fixtures", "out"):
        p.add_argument("--" + key, type=Path, required=True)
    p.add_argument("--jar-sha256", required=True)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--fetch-fixture", action="store_true")
    verify(p.parse_args())
