# SPDX-License-Identifier: GPL-3.0-or-later
"""Private, repeatable comparisons of the packaged human HLA statistics."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

from compare_release import (FREQ, compare_scores, controls, original_scores, prepare, require,
                             sha, test_filters, test_selection, write)
from validation_table import check_benchmark


def verify(args, root):
    scripts = {k: sha(Path(__file__).with_name(k)) for k in
               ("verify.py", "compare_release.py", "validation_table.py")}
    inputs = {"publisher.zip": sha(args.archive), "study.xlsx": sha(args.workbook)}
    jar = args.jar.resolve()
    result = {"jar_sha256": sha(jar), "private_inputs": inputs, "scripts": scripts,
              "full_study_reproduction": False, "upstream_pipeline": "SKIPPED",
              "upstream_component": "Perl numerical and table operations on prepared inputs"}
    result["source_members"] = prepare(args.archive, root)
    controls(root)
    runs = 0

    def run(*params, expected=0):
        nonlocal runs
        runs += 1
        dest = root / f"result{runs}"
        p = subprocess.run([args.java, "-jar", jar, "polysolver", *params, "--out", dest,
                            "--no-log", "--no-config"], capture_output=True, timeout=120)
        require(p.returncode == expected, f"Unexpected exit {p.returncode} on {params[0]} check {runs}")
        info = json.loads((dest / "analysis-status.json").read_text())
        require(info["exit_code"] == expected and (dest / "WARNINGS.md").stat().st_size > 0, "Diagnostics")
        if expected:
            require(not list(dest.glob("*.tsv")) and not list(dest.glob("*.txt")), "Partial result")
            marker = b"FAIL2" if expected == 2 else b"SKIP3"
            require(marker in p.stdout + p.stderr, "Missing recovery message")
        return dest

    result["benchmark"] = check_benchmark(args.workbook, root, run)
    result["profiles"] = test_selection(root, run)
    result["filter"] = test_filters(root, args.perl, run)
    result["typing"] = {}
    for population, inserts in [("Unknown", "0"), ("Unknown", "hist"), ("Asian", "hist"),
                                ("Caucasian", "hist"), ("Black", "0")]:
        ref = original_scores(root, args.perl, population, inserts)
        extra = ["--inserts", root / inserts] if inserts != "0" else []
        dest = run("type", "--alignments", root / "controls.sam", "--frequencies", root / FREQ,
                   "--population", population, *extra)
        result["typing"][population + "-" + inserts] = compare_scores(ref, dest)
    run("benchmark", "--input", root / "absent.tsv", expected=3)
    write(root / "invalid.tsv", "sample\twrong\ncontrol\t1\n")
    run("benchmark", "--input", root / "invalid.tsv", expected=2)
    require(sha(jar) == result["jar_sha256"] and sha(args.archive) == inputs["publisher.zip"]
            and sha(args.workbook) == inputs["study.xlsx"], "Inputs changed")
    result.update(status="PASS", skip_exit=3, invalid_exit=2, commands=runs)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--perl", default="perl")
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not all(p.is_file() for p in (args.jar, args.archive, args.workbook)) or not all(
            shutil.which(p) for p in (args.perl, args.java)):
        parser.exit(3, "SKIP3. Provide Java, Perl, the packaged JAR and both permitted publisher files.\n")
    if args.out.exists():
        parser.exit(2, "FAIL2. Choose a new report path.\n")
    args.perl = str(Path(shutil.which(args.perl)).resolve())
    args.java = str(Path(shutil.which(args.java)).resolve())
    try:
        with TemporaryDirectory() as tmp:
            result = verify(args, Path(tmp))
        with args.out.open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2, sort_keys=True)
            f.write("\n")
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, IndexError) as e:
        parser.exit(2, f"FAIL2. Check versions, files and the comparison. {e}\n")


if __name__ == "__main__":
    main()
