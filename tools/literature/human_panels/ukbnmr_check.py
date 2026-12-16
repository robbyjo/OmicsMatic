"""Compare OmicsMatic with ukbnmr 2.2, released workbooks and independently measured plasma data."""
import argparse
import csv
import math
import re
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def check(condition, message):
    if not condition:
        raise ValueError(message)


def verify_file(path, expected):
    if not path.is_file():
        raise FileNotFoundError(path)
    check(digest(path) == expected, f"{path} differs from the pinned source. Restore the specified edition.")


def run(args, *, capture=False):
    command = list(map(str, args))
    result = subprocess.run(command, check=True, stdout=subprocess.PIPE if capture else sys.stderr)
    if capture:
        return json.loads(result.stdout)


def verify_rap_chain(jar, r, work):
    """Check quoted R output as an unmodified input to the native ratios command."""
    source = work / "correction"
    with (source / "release.tsv").open(encoding="utf-8", newline="") as stream:
        data = list(csv.reader(stream, delimiter="\t"))
    fields = [re.sub(r"^(\d+)-(\d+)\.0$", r"p\1_i\2", k) for k in data[0]]
    check(len(fields) == 39 and sum(k.startswith("p") for k in fields) == 38,
          "Expected the complete 2.2 package example")
    raw = work / "rap.tsv"
    with raw.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(data[1:])

    def cli(operation, f, name, *options):
        run(["java", "-jar", jar, "ukbnmr", operation, "--input", f, "--out", work / name,
             *options, "--no-config", "--no-log"])

    cli("prepare-rap", raw, "prepared")
    cli("correct-original", work / "prepared/raw.tsv", "adjusted", "--algorithm", "2", "--rscript", r)
    expected = list((source / "run-stock-default").glob("*.tsv"))
    check(len(expected) == 5 and all((work / "adjusted" / p.name).read_bytes() == p.read_bytes()
                                    for p in expected), "RAP import changed the default correction tables")
    biomarkers = work / "adjusted/biomarkers.tsv"
    cli("ratios", biomarkers, "recomputed")
    direct = work / "recomputed-original.tsv"
    code = ('a <- commandArgs(TRUE); d <- data.table::fread(file=a[1],na.strings="NA"); '
            'data.table::fwrite(ukbnmr::compute_extended_ratios(d),a[2],sep="\\t",na="NA")')
    run([r, "--vanilla", "-e", code, biomarkers, direct])

    def read_rows(p):
        with p.open(encoding="utf-8", newline="") as stream:
            return list(csv.reader(stream, delimiter="\t"))

    left, right = read_rows(direct), read_rows(work / "recomputed/ratios.tsv")
    check(len(left) == len(right) == 13 and left[0] == right[0], "Recomputed ratio output shape differs")
    for ref, row in zip(left[1:], right[1:]):
        check(len(ref) == len(row) == len(left[0]), "Recomputed ratio width differs")
        for name, a, b in zip(left[0], ref, row):
            if a != b:
                check(name not in {"eid", "visit_index"} and math.isclose(float(a), float(b), rel_tol=5e-14),
                      f"Unexpected RAP chain result for {name}")
    return dict(example_rows=len(data)-1, fields=len(fields), correction_tables_byte_identical=len(expected),
                participant_visits=len(left)-1, recomputed_columns_including_ids=len(left[0]),
                cells_compared=(len(left)-1)*len(left[0]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--rscript", type=Path, required=True, help="Rscript with ukbnmr 2.2")
    parser.add_argument("--work", type=Path, required=True, help="New private directory, keep sample data here")
    parser.add_argument("--sources", type=Path, help="Source directory as described in UKBNMR.md")
    parser.add_argument("--incompatible-library", type=Path, help="Optional negative control with incompatible data.table")
    parser.add_argument("--part", choices=["all", "correction", "donors", "studies", "profiles"], default="all")
    a = parser.parse_args()
    if not __debug__:
        parser.error("Run without Python optimization to enable the component scripts’ assertions.")
    if a.part != "correction" and not a.sources:
        parser.error("Specify --sources for the public-source checks.")
    if a.work.exists():
        parser.error("Specify a new private directory. Keep existing material intact.")
    verify_file(a.jar, a.sha256)
    if not a.rscript.is_file() or not os.access(a.rscript, os.X_OK):
        raise FileNotFoundError(a.rscript)
    groups = ["correction", "donors", "studies", "profiles"] if a.part == "all" else [a.part]
    if "studies" in groups and importlib.util.find_spec("openpyxl") is None:
        sys.exit(skip("Install openpyxl where permitted, or run the other --part selections independently."))
    manifest = read(HERE / "ukbnmr_sources.json")
    for name, info in manifest.items():
        if set(info["parts"]).intersection(groups):
            verify_file(a.sources / name, info["sha256"])
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", R_DATATABLE_NUM_THREADS="1",
                      PYTHONOPTIMIZE="0", PYTHONDONTWRITEBYTECODE="1")
    if os.name == "posix":
        os.umask(0o077)
    work = a.work.resolve()
    work.mkdir(mode=0o700)
    py = sys.executable
    r = a.rscript.resolve()
    rscript = [r, "--vanilla"]
    prerequisite = ('quit(status=if(requireNamespace("ukbnmr", quietly=TRUE) && '
                    'packageVersion("ukbnmr")=="2.2") 0L else 3L)')
    if subprocess.run([*rscript, "-e", prerequisite]).returncode:
        sys.exit(skip("Rscript cannot load ukbnmr 2.2. Restore its isolated R library before retrying."))
    report = {"jar_sha256": a.sha256}
    if "correction" in groups:
        script = TOOLS / "ukbnmr_original_verify.py"
        output = work / "correction.json"
        cmd = [py, script, "--jar", a.jar, "--rscript", r, "--work", work / "correction", "--report", output]
        if a.incompatible_library:
            cmd.extend(["--incompatible-library", a.incompatible_library.resolve()])
        run(cmd)
        correction = read(output)
        check(correction["jar_sha256"] == a.sha256, "Correction benchmark evaluated a different JAR")
        check(len(correction["cases"]) == 5, "Incomplete correction tests")
        warnings = {}
        for case in correction["cases"]:
            name = case["case"]
            messages = work / "correction" / ("run-normal-" + name) / "original-warnings.txt"
            warnings[name] = messages.read_text(encoding="utf-8").splitlines() if messages.is_file() else []
            for line in warnings[name]:
                print(f"WARNING. {name} — {line}", file=sys.stderr)
        report["correction_warnings"] = warnings
        report["correction"] = correction
        report["rap_to_correction_to_ratios"] = verify_rap_chain(a.jar, r, work)
    if {"donors", "studies"}.intersection(groups):
        study = work / "study"
        study.mkdir()
        for name in manifest:
            if name.startswith("study/") and set(manifest[name]["parts"]).intersection(groups):
                shutil.copyfile(a.sources / name, work / name)
        driver = [py, TOOLS / "ukbnmr_study.py"]
        if "donors" in groups:
            run([*driver, "prepare", study])
            run([*rscript, TOOLS / "ukbnmr_study_stock.R", study])
            run([*driver, "donors", study])
            for panel in ("measured", "derived"):
                run(["java", "-jar", a.jar, "ukbnmr", "ratios", "--input", study / (panel + ".tsv"),
                     "--out", study / panel, "--no-config", "--no-log"])
            run([*driver, "compare", study])
            report["ratios"] = read(study / "compare.json")
            report["donor_tables"] = read(study / "donors.json")
            extract = run([py, TOOLS / "ukbnmr_extract_verify.py", "--jar", a.jar, "--rscript", r,
                           "--measurements", study / "measured.tsv", "--work", work / "extract"], capture=True)
            check(extract["package_sha256"] == a.sha256, "Extraction benchmark evaluated a different JAR")
            report["extract"] = extract
        if "studies" in groups:
            if not (study / "nmr-info.tsv").exists():
                run([*rscript, "-e", 'data.table::fwrite(ukbnmr::nmr_info, commandArgs(TRUE)[1], sep="\\t")',
                     study / "nmr-info.tsv"])
            run([*driver, "papers", study])
            report["study_workbooks"] = read(study / "papers.json")
    if "profiles" in groups:
        profile = work / "profiles"
        refs = profile / "refs"
        refs.mkdir(parents=True)
        shutil.copyfile(a.sources / "native/refs/SSFA_C.xpt", refs / "SSFA_C.xpt")
        tar = a.sources / "ukbnmr_2.2.tar.gz"
        run([py, HERE / "ukbnmr_profiles.py", "--stock-tar", tar, "--fields-dir", a.sources / "native/refs",
             "--output", profile / "showcase.tsv"])
        run([*rscript, HERE / "ukbnmr_direct.R", profile])
        report["profile_ratios"] = run([py, HERE / "ukbnmr_ratios.py", "--workspace", profile,
                                        "--jar", a.jar, "--stock-tar", tar], capture=True)
    check(digest(a.jar) == a.sha256, "JAR changed during the comparison")
    with (work / "summary.json").open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"Verified {', '.join(groups)}. Read {work / 'summary.json'}.")


def skip(message):
    print(f"SKIP3. {message} Supply the missing input or runtime and retry in a new directory.", file=sys.stderr)
    return 3


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as e:
        sys.exit(skip(f"Required file or executable unavailable: {e}."))
    except subprocess.CalledProcessError as e:
        if e.returncode == 3:
            sys.exit(skip("A prerequisite is unavailable. Read the diagnostic above."))
        print(f"FAIL2. A comparison failed with exit {e.returncode}. Inspect private logs and use a new directory.", file=sys.stderr)
        sys.exit(2)
    except (ValueError, OSError) as e:
        print(f"FAIL2. {e} Check paths and inputs before retrying in a new directory.", file=sys.stderr)
        sys.exit(2)
