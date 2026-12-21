# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare gwama-sex with the pinned GWAMA 2.2.2 Windows executable on synthetic cohorts."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import random
import re
import subprocess
import sys


PIN = Path(__file__).resolve().parents[3] / "docs/literature/gwama-workflow-validation/LOCAL-RUNTIME.json"
COHORTS = (("west", "M"), ("east", "M"), ("west", "F"), ("east", "F"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(command, directory, expected=0):
    result = subprocess.run(command, capture_output=True, timeout=180, cwd=directory)
    require(result.returncode == expected,
            f"{command[0]} exited {result.returncode}, expected {expected}. "
            f"{result.stdout[-350:]!r} {result.stderr[-650:]!r}")
    return result.stdout.decode(errors="replace")


def write(path, records):
    with path.open("x", encoding="ascii", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(records)


def indexed(path, key):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        names = reader.fieldnames
        require(names and len(set(names)) == len(names) and key in names, f"Bad header in {path}")
        result = {}
        for row in reader:
            require(None not in row and None not in row.values(), f"Ragged {path}")
            require(row[key] and row[key] not in result, f"Empty or duplicate {key} in {path}")
            result[row[key]] = row
    return result


def cases():
    """Effects in first-contributor allele order. None means the variant is absent."""
    yield "null", [(0, .08)] * 4
    yield "underflow", [(1, .01), (1, .01), (-.50, .01), (-.50, .01)]
    yield "opposite", [(.30, .07), (.19, .09), (-.20, .07), (-.29, .04)]
    yield "similar", [(.17, .06), (.1, .055), (.16, .07), (.13, .061)]
    yield "strong", [(.42, .06), (.40, .04), (.19, .12), (.16, .08)]
    yield "male_only", [(-.12, .09), (.21, .06), None, None]
    yield "female_only", [None, None, (-.07, .04), (-.04, .08)]
    yield "singleton", [None, (.06, .04), None, None]
    rng = random.Random(741035)
    for i in range(64):
        yield f"m{i:03}", [(rng.uniform(-.35, .35), rng.uniform(.045, .21))
                            if (i + j) % 9 else None for j in range(4)]


def prepare(root, scale):
    binary = scale == "or"
    columns = ["or", "lower95"] if binary else ["beta", "se"]
    inputs = [["trait", "marker", "cohort", "sex", "ea", "nea", *columns]]
    header = ["MARKERNAME", "EA", "NEA", "N", *(["OR", "OR_95L"] if binary else ["BETA", "SE"])]
    files = [[header] for _ in COHORTS]
    counts, swapped = {}, 0
    for i, (marker, effects) in enumerate(cases()):
        counts[marker] = Counter()
        for j, ((cohort, sex), effect) in enumerate(zip(COHORTS, effects, strict=True)):
            if effect is None:
                continue
            beta, se = effect
            ea, nea = "A", "G"
            if counts[marker] and (i + j) % 3 == 0:
                beta, ea, nea = -beta, nea, ea
                swapped += 1
            pair = (math.exp(beta), math.exp(beta - 1.96 * se)) if binary else (beta, se)
            tokens = [format(x, ".17g") for x in pair]
            inputs.append([scale, marker, cohort, sex, ea, nea, *tokens])
            files[j].append([marker, ea, nea, 2400 + j * 100, *tokens])
            counts[marker][sex] += 1
    write(root/"input.tsv", inputs)
    manifest = []
    for (cohort, sex), rows in zip(COHORTS, files, strict=True):
        name = f"{cohort}-{sex}.txt"
        write(root/name, rows)
        manifest.append([name, sex])
    write(root/"studies.txt", manifest)
    return counts, [len(rows)-1 for rows in files], swapped


def compare(root, scale, counts):
    native = indexed(root/"native/results.tsv", "marker")
    source = indexed(root/"original.out", "rs_number")
    require(source.keys() == native.keys() == counts.keys(), "Variant sets differ")
    checks, peak, missing, zero = Counter(), {}, 0, 0

    def check(field, token, value):
        nonlocal zero
        printed = float(token)
        require(math.isfinite(value) and math.isfinite(printed), f"{marker} nonfinite {field}")
        # Same printed-precision contract as GwamaWorkflowAudit.comparison.
        unit = 10.0 ** Decimal(token).as_tuple().exponent
        tol = .5000001 * unit + 2e-11 * abs(value) + 32 * math.ulp(value)
        if field.endswith("p-value") and printed == 0:
            tol = 0
            zero += 1
        delta = abs(printed - value)
        require(delta <= tol, f"{scale} {marker} {field} GWAMA={token} Java={value} tolerance={tol}")
        checks[field] += 1
        peak[field] = max(peak.get(field, 0), delta)

    for marker, sexes in counts.items():
        row, ref = native[marker], source[marker]
        require(row["trait"] == scale and row["ea"] == ref["reference_allele"] == "A"
                and row["nea"] == ref["other_allele"] == "G", f"{marker} orientation or trait mismatch")
        for prefix, sex in [("", None), ("male_", "M"), ("female_", "F")]:
            n = sexes[sex] if sex else sum(sexes.values())
            if not n:
                require(all(row[prefix+k] == "NA" for k in ["beta", "se", "z", "p"])
                        and all(float(ref[prefix+k]) == -9 for k in ["n_studies", "z", "p-value"]),
                        f"{marker} missing {sex} has an estimate")
                missing += 1
                continue
            require(int(ref[prefix+"n_studies"]) == n, f"{marker} dropped {prefix}contributions")
            beta = float(row[prefix+"beta"])
            se = float(row[prefix+"se"])
            require(se > 0, f"{marker} nonpositive {prefix}SE")
            if scale == "or":
                # Compare the original's reported odds ratios, never its OR_se as a log-scale SE.
                odds, lower, upper = math.exp(beta), math.exp(beta-1.96*se), math.exp(beta+1.96*se)
                values = {"OR": odds, "OR_se": (odds-lower)/1.96, "OR_95L": lower, "OR_95U": upper}
            else:
                values = {"beta": beta, "se": se}
            values.update({"z": float(row[prefix+"z"]), "p-value": float(row[prefix+"p"])})
            for field, value in values.items():
                check(prefix+field, ref[prefix+field], value)
        for short, full in [("p_diff", "gender_differentiated_p-value"),
                            ("p_het", "gender_heterogeneity_p-value")]:
            if len(sexes) == 2:
                check(full, ref[full], float(row[short]))
            else:
                require(row[short] == "NA" and float(ref[full]) == -9, f"{marker} invalid {short}")
    require(missing == 3 and zero > 0, "Missing-stratum or underflow control absent")
    return dict(markers=len(counts), missing_strata=missing, exact_zero_tails=zero,
                checks=dict(checks), numeric_checks=sum(checks.values()), max_errors=peak)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "gwama", "work"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    java, jar, gwama, root = (p.resolve() for p in (args.java, args.jar, args.gwama, args.work))
    for path in (java, jar, gwama, PIN):
        if not path.is_file():
            raise FileNotFoundError(2, "Missing prerequisite", str(path))
    pin = json.loads(PIN.read_text(encoding="utf-8"))["required_retained_original_executable"]
    require(gwama.stat().st_size == pin["bytes"] and sha(gwama) == pin["sha256"],
            "Restore the qualified original GWAMA 2.2.2 Windows executable")
    root.mkdir(parents=True)
    report = dict(jar_sha256=sha(jar), verifier_sha256=sha(__file__), original_sha256=pin["sha256"],
                  numeric_checks=0, markers=0, cases={}, max_errors={}, negative={})
    command = [java, "-jar", jar, "gwama-sex"]
    for scale in ("beta", "or"):
        case = root/scale
        case.mkdir()
        counts, sizes, swapped = prepare(case, scale)
        flags = ["-qt"] if scale == "beta" else []
        log = run([gwama, "-i", "studies.txt", "-o", "original", "--sex", *flags], case)
        actual = re.findall(r"Marker count: (\d+) Markers passing sanity check \(and filters\): (\d+)", log)
        require(actual == [(str(n), str(n)) for n in sizes]
                and "GWAMA program finished current job successfully!" in log,
                f"Incomplete GWAMA run. Inspect {case/'original.err.out'}")
        run([*command, "--input", case/"input.tsv", "--scale", scale, "--out", case/"native"], case)
        result = compare(case, scale, counts)
        result.update(swapped=swapped, contributions=sum(sizes), input_sha256=sha(case/"input.tsv"),
                      original_output_sha256=sha(case/"original.out"))
        report["cases"][scale] = result
        for name in ("markers", "numeric_checks"):
            report[name] += result[name]
        for field, error in result["max_errors"].items():
            report["max_errors"][field] = max(report["max_errors"].get(field, 0), error)
    data = (root/"beta/input.tsv").read_bytes()
    (root/"duplicate.tsv").write_bytes(data + data.splitlines(keepends=True)[-1])
    for name, code in (("missing", 3), ("duplicate", 2)):
        dest = root/name
        run([*command, "--input", root/(name+".tsv"), "--scale", "beta", "--out", dest], root, code)
        require(not (dest/"results.tsv").exists(), f"Partial result admitted on {name} input")
        report["negative"][name] = code
    require(sha(jar) == report["jar_sha256"] and sha(gwama) == report["original_sha256"],
            "Executable changed during comparison")
    (root/"comparison.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False)+"\n",
                                        encoding="utf-8")
    print(report["markers"], "markers,", report["numeric_checks"], "checks against GWAMA 2.2.2")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} before retrying the comparison.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check inputs and runtimes, then use a fresh directory.", file=sys.stderr)
        sys.exit(2)
