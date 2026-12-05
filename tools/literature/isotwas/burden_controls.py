"""Compare both packaged isoTWAS burden engines with independent calls to the 1.0.0 R source.

Run: python3 burden_controls.py APP.jar RELEASE/R/burdenTest.R NEW_DIRECTORY
Requires Java 21+, R with boot, and burden_controls.R next to this script.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess

SOURCE_SHA = "0630163d668de2ee8446f222c109a30d01140b43dd182e4e49964013d9fd44d8"
HEADER = ["Gene", "Feature", "Z", "P", "permute.P", "topSNP", "topSNP.P"]
NUMERIC = ("Z", "P", "permute.P", "topSNP.P")
DUPLICATE = ("duplicate_model", "duplicate_gwas", "cartesian")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def demand(ok, detail):
    if not ok:
        raise ValueError(detail)


def read_table(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def compare(rows, actual):
    demand(rows[0] == actual[0] == HEADER and len(rows) == len(actual), "Results schema/length mismatch")
    errors = dict.fromkeys(NUMERIC, 0.0)
    for expected, observed in zip(rows[1:], actual[1:]):
        demand(len(expected) == len(observed) == len(HEADER), "Invalid row width")
        for field, left, right in zip(HEADER, expected, observed):
            if field not in NUMERIC:
                demand(left == right, f"Mismatch of {field} or feature order")
                continue
            a, b = float(left), float(right)
            demand(math.isfinite(a) and math.isfinite(b), f"Nonfinite {field}")
            if field == "permute.P":
                demand(round(a * 138) == round(b * 138), "Different number of successful permutations")
            demand(math.isclose(a, b, rel_tol=1e-13, abs_tol=1e-15), f"Mismatch of {field}: {a} vs {b}")
            errors[field] = max(errors[field], abs(a - b))
    return errors


def check_case(jar, work, java, rscript, case, engine, exit_code, required_warning="", missing_r=False):
    control = work / "oracle" / ("unique" if case == "unreadable_gwas" else case)
    gwas = work / "unreadable.tsv" if case == "unreadable_gwas" else control / "gwas.tsv"
    name = f"{case}-{engine}" + ("-missing-R" if missing_r else "")
    dest = work / name
    command = [java, "-jar", jar, "isotwas", "burden", "--model", control / "model.tsv",
               "--ld", control / "ld.tsv", "--gwas", gwas, "--gene", "control",
               "--out", dest, "--engine", engine, "--alpha", "1", "--nperms", "137", "--seed", "1789",
               "--rscript", work / "nonexistent-Rscript" if missing_r else rscript]
    if case == "position":
        command += ["--use-pos", "true"]
    if case == "reversed":
        command += ["--model-a1", "REF", "--model-a2", "ALT"]
    proc = subprocess.run(command, capture_output=True, text=True)
    (work / (name + ".log")).write_text(proc.stdout + proc.stderr, encoding="utf-8")
    demand(proc.returncode == exit_code, f"Exit for {name}: {proc.returncode}, expected {exit_code}")
    manifest = (dest / "manifest.yaml").read_text().splitlines()
    state = {0: "completed", 2: "failed", 3: "skipped"}[exit_code]
    demand(f"analysis_status: {state}" in manifest, f"Invalid manifest status in {name}")
    note = (dest / "WARNINGS.md").read_text() if (dest / "WARNINGS.md").exists() else ""
    if required_warning:
        demand(required_warning.lower() in note.lower() and required_warning.lower() in proc.stderr.lower(),
               f"Missing visible {required_warning!r} warning in {name}")
    report = {"exit_code": exit_code, "manifest_status": state}
    if exit_code:
        demand(not (dest / "results.tsv").exists() and not (dest / "status.tsv").exists(), "Published failed results")
        demand(f"{'SKIP' if exit_code == 3 else 'FAIL'}{exit_code}" in note, "Missing exit diagnostic")
        if case in ("malformed", "malformed_unmatched"):
            demand((control / "direct-error.txt").read_text().strip() == "error", "Expected a direct upstream failure")
        report.update(no_result_tables=True, required_user_action_visible=True)
        return name, report
    route = "original" if engine == "original" or case in DUPLICATE else "native"
    demand(f"engine_used: {route}" in manifest, f"Incorrect engine in {name}")
    status = read_table(dest / "status.tsv")
    demand(status == read_table(control / "direct-status.tsv"), f"Status table mismatch in {name}")
    expected, actual = read_table(control / "direct.tsv"), read_table(dest / "results.tsv")
    report.update(engine=route, compared_rows=len(expected)-1, ordered_fields_and_statuses="passed",
                  maximum_absolute_error=compare(expected, actual))
    if case == "allele_disagreement":
        diagnostics = note if route == "native" else (dest / "original.log").read_text()
        demand("first-allele sign rule" in diagnostics and bool(note), "Missing original allele orientation warning")
    return name, report


def run(jar, source, work, rscript, java):
    demand(sha(source) == SOURCE_SHA, "Supply the archived isoTWAS 1.0.0 burdenTest.R")
    work.mkdir(mode=0o700)
    oracle = Path(__file__).resolve().with_suffix(".R")
    subprocess.run([rscript, "--vanilla", oracle, source, work / "oracle"], check=True)
    direct = work / "oracle"
    base = read_table(direct / "unique" / "direct.tsv")
    reverse = read_table(direct / "reversed" / "direct.tsv")
    for a, b in zip(base[1:], reverse[1:]):
        demand(float(a[2]) == -float(b[2]) and a[3:] == b[3:], "ALT/REF sign control is uninformative")
    demand(len(base) == 4, "Expected two multivariant features and an intervening singleton")
    cases = []
    for case in ("unique", "reversed", "position", "allele_disagreement", "all_skipped"):
        for engine in ("auto", "native", "original"):
            warning = "No transcript" if case == "all_skipped" else ""
            cases.append((case, engine, 0, warning, False))
    for case in DUPLICATE:
        cases += [(case,"auto",0,"Repeated matched SNP",False), (case,"original",0,"",False),
                  (case,"native",2,"Use --engine auto or original",False)]
    for case in ("malformed", "malformed_unmatched"):
        cases += [(case,engine,2,"FAIL2",False) for engine in ("auto","native","original")]
    cases += [("unique","original",3,"Install R",True), ("cartesian","auto",3,"Install R",True),
              ("unique","auto",0,"",True)]
    inaccessible = work / "unreadable.tsv"
    inaccessible.write_bytes((direct / "unique" / "gwas.tsv").read_bytes())
    inaccessible.chmod(0)
    demand(not os.access(inaccessible, os.R_OK), "Use an unprivileged POSIX account for the unreadable-file test")
    cases += [("unreadable_gwas",engine,3,"Supply a readable input file",False) for engine in ("auto","original")]
    records, failures = {}, []
    for config in cases:
        try:
            name, result = check_case(jar, work, java, rscript, *config)
            records[name] = result
        except (OSError, ValueError) as error:
            failures.append({"case": list(config), "error": str(error)})
    inaccessible.chmod(0o600)
    r_version, boot_version = (direct / "versions.txt").read_text().splitlines()
    result = {
        "status": "failed" if failures else "passed", "scope": "Synthetic released-API burdenTest software controls",
        "upstream": "https://doi.org/10.5281/zenodo.8322994", "source_file": "R/burdenTest.R",
        "source_sha256": SOURCE_SHA, "jar_sha256": sha(jar), "R": r_version, "boot": boot_version,
        "java": subprocess.run([java,"-version"], capture_output=True,text=True,check=True).stderr.splitlines()[0],
        "seed": 1789, "permutations": 137, "number_of_cli_calls": len(cases), "observed": records,
        "replay_sources_sha256": {oracle.name: sha(oracle), Path(__file__).name: sha(Path(__file__))},
        "summary": {
            "matched_result_rows_across_calls": sum(x.get("compared_rows", 0) for x in records.values()),
            "completed_calls": sum(x["exit_code"] == 0 for x in records.values()),
            "expected_input_failures": sum(x["exit_code"] == 2 for x in records.values()),
            "expected_dependency_skips": sum(x["exit_code"] == 3 for x in records.values()),
        },
        "independent_reference": "Original R function called directly with ordered features, C collation, named row and column indexing, and R Rejection RNG sampling.",
        "coverage": ["model/GWAS Cartesian joins", "ALT/REF first-allele sign", "unmatched allele warning",
                     "position-derived keys, Beta/SE, unnamed first LD field", "model R2 cutoff equality and absent SNP",
                     "malformed matched weight and unmatched GWAS score", "existing unreadable GWAS file",
                     "R unavailable with/without an original-engine requirement"],
        "failures": failures,
    }
    (work / "BURDEN-CONTROLS.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({"passed": len(records), "failed": failures}))
    return bool(failures)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "source", "new_directory"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    opt = parser.parse_args()
    raise SystemExit(run(opt.jar.resolve(), opt.source.resolve(), opt.new_directory.resolve(), opt.rscript, opt.java))
