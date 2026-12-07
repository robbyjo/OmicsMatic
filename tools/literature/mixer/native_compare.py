"""Compare native point estimates and whole replicate summaries to the archived original MiXeR code."""
import argparse
import csv
import hashlib
import json
import math
import os
import re
from pathlib import Path
import subprocess

GROUPS = ("partial.1.fit1", "partial.2.fit1", "partial.1.test1", "partial.2.test1", "partial.fit2", "partial.test2")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def compare(expected, actual, name, summary):
    if isinstance(expected, dict):
        if not isinstance(actual, dict) or set(expected) != set(actual):
            raise ValueError(f"{name} fields differ: {list(expected)} vs {list(actual)}")
        for key, value in expected.items():
            compare(value, actual[key], f"{name}/{key}", summary)
    elif isinstance(expected, list):
        if not isinstance(actual, list) or len(expected) != len(actual):
            raise ValueError(f"{name} array size differs")
        for i, (a, b) in enumerate(zip(expected, actual)):
            compare(a, b, f"{name}/{i}", summary)
    elif isinstance(expected, (int, float)):
        if not isinstance(actual, (int, float)):
            raise ValueError(f"{name} needs numeric value")
        summary["numeric_values"] += 1
        if not math.isfinite(expected) or not math.isfinite(actual):
            if not ((math.isnan(expected) and math.isnan(actual)) or expected == actual):
                raise ValueError(f"{name} nonfinite class differs")
            summary["matching_nonfinite"] += 1
            return
        difference = abs(expected - actual)
        scale = max(1.0, abs(expected))
        summary["max_absolute_error"] = max(summary["max_absolute_error"], difference)
        summary["max_scaled_error"] = max(summary["max_scaled_error"], difference / scale)
        if difference > 5e-10 * scale:
            raise ValueError(f"{name}: original={expected}, Java={actual}")
    elif expected != actual:
        raise ValueError(f"{name} string or missingness differs: {expected} vs {actual}")


def counters():
    return dict(numeric_values=0, matching_nonfinite=0, max_absolute_error=0.0, max_scaled_error=0.0)


def command(cmd, output, env=None):
    with output.open("w") as log:
        subprocess.run([str(x) for x in cmd], check=True, stdout=log, stderr=subprocess.STDOUT, env=env)


def run(jar, runtime, original, work, group, pattern):
    path = work / group
    path.mkdir(parents=True)
    env = dict(os.environ, MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "mpl-cache"))
    native = ["java", "-Xmx3g", "-jar", jar, "mixer"]
    inputs, points = [], counters()
    for rep in (1, 2):
        source = original / pattern.replace("@", str(rep))
        inputs.append(source)
        target = path / f"architecture-{rep}"
        command(native + ["architecture", "--input", source, "--out", target], path / f"architecture-{rep}.log")
        raw = json.loads(source.read_bytes())
        with (target / "architecture.tsv").open() as f:
            actual = {r["parameter"]: float(r["point_estimate"]) for r in csv.DictReader(f, delimiter="\t")}
        reference = {k: v["point_estimate"] for k, v in raw["ci"].items() if "point_estimate" in v}
        if raw["analysis"] == "bivariate":
            # scipy's bivariate-normal CDF is the independent implementation used by original mixer_figures.
            script = "from scipy.stats import multivariate_normal as mv; import sys; r=float(sys.argv[1]); print(2*mv([0,0],[[1,r],[r,1]]).cdf([0,0]))"
            concordant = subprocess.check_output([str(runtime / "bin/python"), "-c", script,
                                                  str(raw["params"]["rho_beta"])], text=True)
            reference["fraction_concordant_within_shared"] = float(concordant)
        compare(reference, actual, f"{group}.rep{rep}.architecture", points)
    manifest = path / "inputs.txt"
    manifest.write_text("".join(str(p) + "\n" for p in inputs))
    command(native + ["combine", "--inputs", manifest, "--out", path / "java-combined"], path / "java-combined.log")
    command([runtime / "bin/python", runtime / "precimed/mixer_figures.py", "combine",
             "--json", original / pattern, "--rep2use", "1,2", "--out", path / "upstream"],
            path / "original-combined.log", env)
    official = json.loads((path / "upstream.json").read_bytes())
    computed = json.loads((path / "java-combined/combined.json").read_bytes())
    combined = counters()
    compare(official, computed, group + ".combined", combined)
    return dict(input_sha256={str(p.relative_to(original)): sha(p) for p in inputs}, architecture=points, combined=combined,
                combined_sections=sorted(official), combined_parameters=sorted(official["ci"]),
                official_combined_sha256=sha(path / "upstream.json"), native_combined_sha256=sha(path / "java-combined/combined.json"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "runtime", "original", "work", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--groups", nargs="+", choices=GROUPS, default=GROUPS)
    parser.add_argument("--case", action="append", default=[], metavar="NAME=PATTERN",
                        help="Use a named pair of real fit/test paths containing @ for replicate number, relative to --original.")
    args = parser.parse_args()
    cases = {g: g + ".rep@.json" for g in args.groups}
    if args.case:
        cases = {}
        for spec in args.case:
            name, pattern = spec.split("=", 1)
            if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) or name in cases or "@" not in pattern or Path(pattern).is_absolute() or ".." in Path(pattern).parts:
                parser.error("Invalid or duplicate case: " + spec)
            cases[name] = pattern
    results = {name: run(args.jar.resolve(), args.runtime.resolve(), args.original.resolve(),
                         args.work.resolve(), name, pattern) for name, pattern in cases.items()}
    record = dict(status="PASS", jar_sha256=sha(args.jar), reference="Unmodified MiXeR 1.3.0 container programs",
                  tolerance="abs(error) <= 5e-10 * max(1,abs(original)), exact nonfinite classes and structure",
                  groups=results)
    args.out.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
