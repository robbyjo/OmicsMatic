# SPDX-License-Identifier: GPL-3.0-or-later
"""Check packaged LDSC matrix inference against base R, with no downloads."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
EXAMPLE = TOOLS / "genomicsem_prep/make_example.py"
SETUP = TOOLS / "multivariate_ldsc/verify.py"
FIXTURES = TOOLS / "genomicsem_workflow/fixtures"
RISK_URL = ("https://raw.githubusercontent.com/AnnaFurtjes/genomicPCA/"
            "87b3d2e3948d0fca43bd98116b7bbf6e43bf3253/data/risk_taking_stand.RData")
RISK_SHA = "21fff945c2ccfa20a52403d679da552c517eb5d379f27ee1d663085894e60f25"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(file):
    with file.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(file, reference, factors=False):
    x, y = read(file), read(reference)
    require(len(x) == len(y) > 0, str(file))
    errors = []
    for actual, ref in zip(x, y):
        require(set(actual) == set(ref), f"Columns differ in {file}")
        for key, value in ref.items():
            if key in ("id", "pair", "left", "right", "trait"):
                require(actual[key] == value, f"Order differs in {file}")
                continue
            a, b = float(actual[key]), float(value)
            if key == "Factor1":
                a = abs(a)
            # Compare very small probabilities on the log scale as well.
            tol = 5e-4 if factors else 2e-11
            require(math.isfinite(a) and math.isfinite(b)
                    and math.isclose(a, b, rel_tol=tol, abs_tol=tol if factors else 1e-13),
                    f"{file} {key} Java {a} R {b}")
            errors.append(abs(a-b))
    return dict(rows=len(x), fields=len(errors), max_abs=max(errors))


def screens(run, root):
    folder = root / "ldsc"
    s, v = (read(folder / f"{name}.tsv") for name in ("S", "V"))
    samples = ["T1", "T2", "T3", "T4"]
    require([r["id"] for r in s] == samples, "Trait order")
    packed = {r["id"]: r for r in v}
    mapping = {
        "p131": "ID\tTRAIT\tTARGET\none\tT1\tT2\ntwo\tT3\tT2\nthree\tT4\tT2\n",
        "p140-delta": "ID\tFAMILY\tADJUSTED\tBASE\none\tA\tT1\tT2\ntwo\tA\tT3\tT4\n",
    }
    reports = {}
    for profile, rows in mapping.items():
        path = root / (profile + ".tsv")
        path.write_text(rows, encoding="utf8")
        cmd = ["ldsc-tools", "inference", "--profile", profile, "--complete", "true"]
        out = run(profile, [*cmd, "--mapping", path, "--covariance", folder / "S.tsv",
                            "--sampling", folder / "V.tsv"])
        replay = run(profile + "-replay", [*cmd, "--input", out / "prepared.tsv"])
        require((out / "decisions.tsv").read_bytes() == (replay / "decisions.tsv").read_bytes(),
                "Prepared and matrix decisions differ")
        decisions = read(out / "decisions.tsv")
        prepared = read(out / "prepared.tsv")
        for row, expected in zip(prepared, rows.splitlines()[1:]):
            a, b = expected.split("\t")[-2:]
            x, y = s[samples.index(a)], s[samples.index(b)]
            aa, bb = f"{a}:{a}", f"{b}:{b}"
            vx, vy = float(packed[aa][aa]), float(packed[bb][bb])
            if profile == "p131":
                ab = ":".join(sorted((a,b)))
                z = float(x[b])/math.sqrt(float(packed[ab][ab]))
                values = {"H2_Z": float(x[a])/math.sqrt(vx),
                          "COV_P": math.erfc(abs(z)/math.sqrt(2)), "COV_Z": z}
            else:
                ratio = float(x[a])/float(y[b])
                cov = float(packed[aa][bb])
                se = math.sqrt(vx + ratio*ratio*vy - 2*ratio*cov)/abs(float(y[b]))
                row = next(r for r in decisions if r["ID"] == row["ID"])
                values = {"RATIO": ratio, "SE": se, "COV": cov}
            for key, expected_value in values.items():
                require(math.isclose(float(row[key]), expected_value, rel_tol=2e-11, abs_tol=1e-300),
                        f"{profile} {key} disagrees")
        require(len(prepared) == len(rows.splitlines())-1, "Mapping count")
        require(len(decisions) == (6 if profile == "p131" else 2), "Decision count")
        reports[profile] = dict(decisions=len(decisions), identical_replay=True, estimates=len(prepared))
    return reports


def main(args):
    java, jar, rscript, risk, root = (x.resolve() for x in
                                      (args.java, args.jar, args.rscript, args.risk, args.out))
    for path in (java, jar, rscript, risk, EXAMPLE, SETUP):
        if not path.is_file():
            raise FileNotFoundError(path)
    require(hashlib.sha256(risk.read_bytes()).hexdigest() == RISK_SHA, "Restore " + RISK_URL)
    root.mkdir()
    failures = {}

    def run(name, flags, code=0):
        dest = root / name
        cmd = [java, "-Dstdout.encoding=UTF-8", "-Dstderr.encoding=UTF-8", "-jar", jar, *flags, "--out", dest]
        proc = subprocess.run(cmd, cwd=root, capture_output=True, encoding="utf8", errors="replace")
        require(proc.returncode == code, f"{name} exit {proc.returncode} {proc.stderr[-900:]}")
        status = json.loads((dest / "analysis-status.json").read_text(encoding="utf8"))
        require(status["exit_code"] == code, name + " status")
        if code:
            token = "FAIL2" if code == 2 else "SKIP3"
            require(token in proc.stderr and token in (dest / "WARNINGS.md").read_text(encoding="utf8")
                    and not list(dest.glob("*.tsv")), name + " warning or leaked results")
            failures[name] = code
        return dest

    runpy.run_path(str(EXAMPLE))["make"](root / "unused", None, root / "example")
    source = runpy.run_path(str(SETUP))
    source["setup"](root, "baseline", *source["CASES"]["baseline"])
    panel = run("ldsc", ["genomicsem-tools", "ldsc", "--traits", "baseline/traits.tsv",
                         "--ld", "example/ld", "--wld", "example/wld", "--chr", "4",
                         "--blocks", "40", "--stand", "true", "--chisq-max", "100"])
    subprocess.run([rscript, "--vanilla", HERE / "compare.R", risk, FIXTURES], cwd=root, check=True)
    results = {}
    for name in ("ldsc", "risk", "nonperfect4", "hierarchical6"):
        folder = root / name
        cmd = ["ldsc-tools", "correlations", "--covariance", folder / "S.tsv",
               "--sampling", folder / "V.tsv", "--contrasts", folder / "contrasts.tsv"]
        out = run(name + "-joint", cmd)
        checks = {}
        for table in ("correlations", "differences", "R", "V_rg"):
            checks[table] = compare(out / (table + ".tsv"), folder / ("ref-" + table + ".tsv"))
        if name in ("risk", "ldsc"):
            for label in ("S", "S_Stand") if name == "ldsc" else ("S",):
                efa = run(name + "-" + label + "-efa",
                          ["r-stats", "factor", "--input", folder / (label + ".tsv"),
                           "--factors", "1", "--rotation", "none"])
                fit, = read(efa / "models.tsv")
                require(fit["statistic"] == fit["p"] == "NA", "A common N was silently assigned")
                checks[label + "_efa"] = compare(efa / "factor-1/loadings.tsv",
                                                 folder / "ref-loadings.tsv", True)
        results[name] = checks
    decisions = screens(run, root)
    raw = ["ldsc-tools", "correlations", "--covariance", panel / "S.tsv", "--sampling"]
    run("missing-v", [*raw, "not-available"], 3)
    run("wrong-v", [*raw, "risk/V.tsv"], 2)
    (root / "bad.tsv").write_text("ID\tLEFT\tRIGHT\ntest\tT1:T2\tT1:T2\n", encoding="utf8")
    run("self-contrast", [*raw, panel / "V.tsv", "--contrasts", "bad.tsv"], 2)
    infer = ["ldsc-tools", "inference", "--profile", "p131", "--mapping", "p131.tsv", *raw[2:], panel / "V.tsv"]
    run("unconfirmed", infer, 3)
    run("mixed", [*infer, "--complete", "true", "--input", "p131/prepared.tsv"], 2)
    run("missing-factor-input", ["r-stats", "factor", "--input", "absent", "--factors", "1",
                                "--rotation", "none"], 3)
    report = dict(public_example=dict(url=RISK_URL, sha256=RISK_SHA), reference="base R complex-step and factanal",
                  comparisons=results, inference=decisions, negative=failures,
                  software_examples_only=True, paper_reproduction=False)
    (root / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    print("Passed joint covariance, differences, screens, factor estimates and skip/failure checks.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "risk", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    try:
        main(parser.parse_args())
    except FileNotFoundError as error:
        parser.exit(3, f"SKIP3. Supply the missing local prerequisite. {error}\n")
    except (OSError, ValueError, subprocess.CalledProcessError, KeyError, StopIteration) as error:
        parser.exit(2, f"FAIL2. Correct inputs or installation and retry with a new directory. {error}\n")
