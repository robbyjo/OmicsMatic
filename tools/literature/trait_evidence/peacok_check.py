"""Run PEACOK public study and independent controls in a new private directory."""
import argparse
import csv
import hashlib
import json
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess
import sys

TOOLS = Path(__file__).resolve().parents[1]
STUDIES = {
    "41588_2024_1884_MOESM4_ESM.xlsx": "06a184d1ce1ad1d913afe58160086e8c2ae295c4ab4d84d51778cc34875545ee",
    "41586_2025_10087_MOESM3_ESM.xlsx": "bf44355a3c467e94794ebb82c8b3323ad055ee4591634eac52a208562276dd93",
    "PMC11387196.1.pdf": "1ff9ece97a0508682d3c4a087f1b95b3ea6b99a4fbcaf37c15f43f1dc6de8144",
    "collapsing_analysis.Rmd": "21708823abb174a206e4eb57ce81200272adb75db5a5391f80688d2894bd7601",
    "figure2.R": "47e2e44f072e3ff18d20220cdfdc781dc6f67f3e086989aa3c0873e406359e2a",
}
INDEPENDENT = {
    "apoeapoc.rda": "8bc3c06c03b04042524f5831222a32fe5506cec1269f10488ad3f983a9ce3518",
    "ALL.rda": "ed394602065429adb06d2701924c91ee565921bfb4b0e85f80192767fcad51ae",
    "RXQ_RX_J.xpt": "6196e6753f9bf23b47456f4fcc2d32de05f89388b512594d02b0735949165545",
}


def digest(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run(cmd, expected=0):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, text=True)
    if p.returncode != expected:
        raise RuntimeError(f"Expected exit {expected} from {cmd[0]}, got {p.returncode}")
    return p.stdout


def py(name, *args):
    return run([sys.executable, "-B", TOOLS / ("peacok_" + name + ".py"), *args])


def r(name, *args):
    return run(["Rscript", "--vanilla", TOOLS / ("peacok_" + name + ".R"), *args])


def cli(jar, op, dest, *args, expected=0):
    cmd = ["java", "-Xmx1536m", "-jar", jar, "peacok", op, *args, "--out", dest, "--no-log", "--no-config"]
    run(cmd, expected)
    if expected:
        assert (dest / "WARNINGS.md").is_file()


def evaluate_studies(a):
    refs = a.out / "refs"
    results = a.out / "studies"
    py("study_verify", "--refs", refs, "--jar", a.jar, "--out", results,
       "--r-script", TOOLS / "peacok_study_burden.R", "--sha256", digest(a.jar))
    info = json.loads((results / "study.json").read_text())
    readxl = r("study_dictionary", refs / "41586_2025_10087_MOESM3_ESM.xlsx",
               results / "S4_binary_variant_level/phenotypes.tsv")
    assert readxl.split()[:3] == ["15247", "8", "121976"]
    info["readxl_cells"] = 121976
    assert sum(x["matching_numeric_margins"] for x in info["contingencies"].values()) == 33185
    assert info["R003"]["figure"]["within_0_005_effect_lower_upper"] == [15, 14, 15]
    assert info["R003"]["table7"]["retained_variants"] == 62
    assert info["R003"]["table7"]["retained_genes"] == 19
    assert info["R003"]["released_best_gene_phenotype_pairs"] == 26
    # Require measured PC2 results when the input purports to be complete.
    fail = a.out / "incomplete-secondary"
    cli(a.jar, "select-burdens", fail, "--input", refs / "ST10 Collapsing.tsv",
        "--coverage", "complete", expected=2)
    assert not (fail / "best.tsv").exists()
    info["incomplete_as_complete_exit"] = 2
    return info


def regressions(a):
    direct, java = a.out / "direct", a.out / "native"
    r("association_reference", a.out / "refs", direct, a.library)
    py("association_verify", "run", a.jar, direct, java)
    return json.loads(py("association_verify", "compare", a.jar, direct, java))


def association(a):
    py("original_check", "--jar", a.jar, "--library", a.library,
       "--apoe", a.out / "refs/apoeapoc.rda", "--output", a.out / "apoe")
    return json.loads((a.out / "apoe/verified.json").read_text())



def medication(a):
    codes = a.out / "refs/datacode-19.tsv"
    inputs = a.out / "nhanes.tsv"
    output = a.out / "medications"
    py("nhanes_prepare", "--xpt", a.out / "refs/RXQ_RX_J.xpt", "--dictionary", codes, "--output", inputs)
    cutoffs = ["--min-group", "20", "--min-total", "500"]
    cli(a.jar, "parse-original", output, "--input", inputs, "--field", "41202", "--indicator", "ALL",
        "--codes", "character", "--dictionary", codes, "--r-library", a.library, *cutoffs)
    info = json.loads(py("original_parse_check", "--input", inputs, "--dictionary", codes,
                         "--results", output, *cutoffs))
    assert info["membership_comparisons"] == 1795276 and len(rows(output / "counts.tsv")) == 194
    return info


def dictionaries(a):
    refs, native = a.out / "refs", a.out / "java-dictionaries"
    native.mkdir()
    r("dictionary_original", a.out, a.library)
    shutil.copyfile(refs / "S1_phenotypes.tsv", a.out / "R041-S1-public-definitions.tsv")
    latin = "datacode-497.tsv"

    def check_one(path):
        cli(a.jar, "annotate-codes", native / path.name, "--input", path,
            expected=2 if path.name == latin else 0)

    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        list(pool.map(check_one, sorted(refs.glob("datacode-*.tsv"))))
    py("dictionary_compare", a.out, native.name)
    info = json.loads((a.out / "dictionary-comparison.json").read_text())
    assert len(info["dictionaries"]) == 415 and set(info["unavailable"]) == {latin}
    assert info["unavailable"][latin]["original"] == "FALSE"
    assert (info["compared_rows"], info["compared_cells"], info["different_cells"]) == (86556, 620946, 49)
    # Compare the explicitly transcoded R input to Java reading the original single-byte file.
    retry = a.out / "encoding"
    (retry / "refs").mkdir(parents=True)
    (retry / "refs" / latin).write_text((refs / latin).read_text(encoding="latin1"), encoding="utf-8")
    r("dictionary_original", retry, a.library)
    cli(a.jar, "annotate-codes", retry / "java", "--input", refs / latin, "--encoding", "ISO-8859-1")
    old, new = rows(retry / "stock" / latin), rows(retry / "java/codes.tsv")
    assert old == new and len(new) == 995
    summary = {k: info[k] for k in ("compared_rows", "compared_cells", "different_cells", "study_fields")}
    summary["different_by_field"] = {k: v["fields"] for k, v in info["discrepancies"].items()}
    summary["latin1"] = dict(rows=len(new), cells=sum(map(len, new)), utf8_exit=2)
    return summary


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the comparison assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, default=Path.cwd())
    for key in ("jar", "refs", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=2, choices=range(1, 9))
    parser.add_argument("--studies-only", action="store_true",
                        help="Use just the two workbooks, article PDF and two released scripts")
    args = parser.parse_args()
    os.umask(0o077)
    for key in ("jar", "refs", "out", "library"):
        setattr(args, key, getattr(args, key).resolve())
    if not args.jar.is_file() or not args.refs.is_dir():
        parser.exit(3, "SKIP3. Supply the built JAR and the public references directory.\n")
    needed = dict(STUDIES)
    if not args.studies_only:
        needed.update(INDEPENDENT)
        if not args.library.is_dir() or len(list(args.refs.glob("datacode-*.tsv"))) != 416:
            parser.exit(3, "SKIP3. Restore the 416 UKB dictionaries and PEACOK 1.0.7 R library.\n")
    for name, expected in needed.items():
        if not (args.refs / name).is_file():
            parser.exit(3, f"SKIP3. Restore {name} from the pinned source.\n")
        if digest(args.refs / name) != expected:
            parser.exit(2, f"FAIL2. Check release and digest for {name}.\n")
    if not args.studies_only and not (args.refs / "outcome-info.tsv").is_file():
        parser.exit(3, "SKIP3. Supply outcome-info.tsv alongside the dictionaries.\n")
    args.out.mkdir(parents=True, exist_ok=False)
    refs = args.out / "refs"
    refs.mkdir()
    for name in needed:
        shutil.copyfile(args.refs / name, refs / name)
    if not args.studies_only:
        for f in list(args.refs.glob("datacode-*.tsv")) + [args.refs / "outcome-info.tsv"]:
            shutil.copyfile(f, refs / f.name)
    py("study_export", "--stage", refs)
    result = dict(jar_sha256=digest(args.jar), checker_sha256=digest(Path(__file__)), inputs=needed)
    checks = [evaluate_studies]
    if not args.studies_only:
        checks.extend((regressions, association, medication, dictionaries))
    with ThreadPoolExecutor(max_workers=min(args.jobs, len(checks))) as pool:
        pending = {test.__name__:pool.submit(test, args) for test in checks}
        for name, job in pending.items():
            result[name] = job.result()
    if digest(args.jar) != result["jar_sha256"]:
        raise RuntimeError("The JAR changed during the comparison")
    (args.out / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Verified " + ", ".join(pending))


if __name__ == "__main__":
    main()
