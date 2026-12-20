"""Check metal-native overlap against the two archived 2020-05-05 captures.

Run with Python 3.11+. No original executable is needed. The two captures
use the same synthetic signed P values and test different output settings.
"""
import argparse
import json
import math
from pathlib import Path
import re
from statistics import NormalDist
import subprocess
import sys
import tempfile
import zipfile

from check import (ARCHIVE, ARCHIVE_SHA256, ORIGINAL_SHA256, INPUT, OUTPUT, CONTROL,
                   check_control, close, compare_reference, original_header,
                   require, sha, table, unique)


BINS = "study lower_weight upper_weight markers fitted rho".split()
CASES = ("overlap", "overlap-post-gc")


def verify_bin(rows, console, paired):
    """Check the fit population from the two inputs and rho from the original log."""
    row, = rows
    logged, = re.findall(r"^## Samples overlap for (\d+) marker\(s\) with "
                         r"(\d+)<=WEIGHT<(\d+): (-?\d+\.\d+)\s*$", console, re.M)
    fitted, lower, upper = map(int, logged[:3])
    selected = sum(abs(x) < 1 and abs(y) < 1 for x, y in paired.values())
    require((fitted, lower, upper) == (selected, 20000, 21000) and selected == 947,
            "Changed source fit population or weight bin")
    require(tuple(int(row[k]) for k in BINS[:-1]) == (2, lower, upper, len(paired), fitted),
            f"Unexpected native fit population {row}")
    rho = float(row["rho"])
    source = float(logged[3])
    print_limit = .5 * 10 ** -len(logged[3].split(".")[1]) + math.ulp(source)
    # Treat convergence of the fitted coefficient separately from the strict
    # precision checks on every printed statistic (including Weight and N).
    tolerance = 1e-6
    delta = rho - source
    require(math.isfinite(rho) and abs(delta) <= tolerance,
            f"Overlap correlation differs. Java {rho}, original {logged[3]}, tolerance {tolerance}")
    match = abs(delta) <= print_limit
    if not match:
        print(f"WARNING. Estimated rho differs from the printed reference. Java {rho}, "
              f"METAL {logged[3]}, signed difference {delta}. Check rho_comparison.", file=sys.stderr)
    fit = dict(study=2, lower_weight=lower, upper_weight=upper, markers=len(paired), fitted=fitted, rho=rho)
    comparison = dict(original=logged[3], java=rho, delta=delta, absolute_error=abs(delta),
                      matches_printed_precision=match, print_tolerance=print_limit, optimizer_tolerance=tolerance)
    return fit, comparison


def signed_scores(rows, with_frequency):
    scores = {}
    for r in rows:
        marker = r["MARKER"]
        require(marker not in scores and (r["ALLELE1"], r["ALLELE2"], r["STRAND"]) == ("A", "C", "+")
                and r["EFFECT"] in ("1", "-1") and r["N"] == "10000" and r["STDERR"] == "-"
                and r["FREQ"] == (".3" if with_frequency else "-"), "Unexpected cohort inputs")
        scores[marker] = -int(r["EFFECT"]) * NormalDist().inv_cdf(float(r["PVALUE"]) / 2)
    return scores


def verify_values(paired, primary, original, secondary, rho, frequency):
    """Independently check full-precision statistics for the equal-N, two-study inputs."""
    weight = 20000 * (1 + rho)
    n = 20000 - 10000 * rho
    mean = 6000 / weight
    spread = math.sqrt(1800 / weight - mean ** 2)
    anomalies = 0
    for marker, (x, y) in paired.items():
        row = primary[marker]
        score = 100 * (x + y) / math.sqrt(weight)
        fitted = 100 * score / math.sqrt(weight)
        q = (x - fitted) ** 2 + (y - fitted) ** 2
        log_het = 0 if q < 1e-7 else math.log10(math.erfc(math.sqrt(q / 2)))
        for key, expected in (("Weight", weight), ("N", n), ("DeclaredN", 20000), ("Zscore", score),
                              ("HetChiSq", q), ("HetISq", 100 * (q - 1) / q if q > 1 else 0),
                              ("log10HetP", log_het)):
            close(row[key], expected, f"{marker} {key}")
        if frequency:
            close(row["Freq1"], mean, marker + " frequency")
            close(row["FreqSE"], spread, marker + " frequency spread")
            for key in ("MinFreq", "MaxFreq"):
                close(row[key], .3, marker + " " + key)
            anomalies += float(row["Freq1"]) < float(row["MinFreq"])
        if secondary:
            # The original reopens its printed primary table with WEIGHTLABEL N.
            seed = original[marker]
            z = -NormalDist().inv_cdf(float(seed["P-value"]) / 2)
            z = math.copysign(z, float(seed["Zscore"])) / math.sqrt(1.1)
            close(secondary[marker]["Weight"], float(seed["N"]), marker + " post-GC weight")
            close(secondary[marker]["Zscore"], z, marker + " post-GC Z")
            close(secondary[marker]["DeclaredN"], 20000, marker + " post-GC DeclaredN")
    require(anomalies == (len(primary) if frequency else 0), "Original frequency anomaly lost")
    return anomalies


def check_case(args, archive, name, work):
    def read(key):
        return archive.read(f"bundle-views/{name}/{key}")

    def settings(key):
        return {r["key"]: r["value"] for r in table(read(key), ["key", "value"])}

    frequency = name == "overlap"
    post = "off" if frequency else "1.1"
    request, completed = settings("REQUEST.tsv"), settings("COMPLETED.tsv")
    require(request["executable_sha256"] == ORIGINAL_SHA256 and request["release"] == "2020-05-05"
            and request["scheme"] == "SAMPLESIZE" and request["overlap"] == "ON"
            and request["heterogeneity"] == "ON" and request["z_cutoff"] == "1"
            and request["frequency"] == ("ON" if frequency else "OFF")
            and request["post_genomic_control"].lower() == post and completed["result_admitted"] == "true"
            and completed["markers"] == "2000" and completed["input_rows"] == "4000",
            "Unexpected original analysis or admission")
    studies = table(read("inputs/STUDIES.tsv"), ["study", "file", "genomic_control"])
    require([(r["file"], r["genomic_control"]) for r in studies] == [
        ("0000.tsv", "OFF"), ("0001.tsv", "OFF")], "Changed study order or genomic control")
    inputs, data = [], []
    for study in studies:
        path = work / study["file"]
        source = read("inputs/" + path.name)
        path.write_bytes(source)
        inputs.append(path)
        data.append(signed_scores(table(source, INPUT), frequency))
    a, b = data
    require(a.keys() == b.keys() and len(a) == 2000, "Unexpected input marker set")
    paired = {marker: (a[marker], b[marker]) for marker in a}

    def original(stage):
        prefix = "stages/" + stage + "/"
        require(settings(prefix + "PROCESS-FINISHED.tsv")["exit_code"] == "0", "Failed original stage")
        header = original_header("samplesize", frequency, stage == "post-gc",
                                 stage == "primary" and post != "off")
        if stage == "primary":
            header.insert(header.index("Zscore") + 1, "N")
        rows = unique(table(read(prefix + "result1.tbl"), header))
        require(rows.keys() == paired.keys(), "Original marker set mismatch")
        return rows

    output = work / "output"
    command = [args.java, "-jar", args.jar, "metal-native", "--scheme", "samplesize",
               "--inputs", *inputs, "--overlap", "on", "--z-cutoff", "1", "--out", output]
    if post != "off":
        command.extend(["--post-gc", post])
    launched = subprocess.run(command, cwd=work, timeout=120, stderr=subprocess.PIPE)
    sys.stderr.buffer.write(launched.stderr)
    launched.check_returncode()
    status = json.loads((output / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0 and status["status"] in ("completed", "completed-with-warnings"),
            f"Native analysis failed {status}")
    if frequency:
        require(status["status"] == "completed-with-warnings", "Frequency warning missing from status")
        for message in ((output / "WARNINGS.md").read_text(encoding="utf-8"), launched.stderr.decode()):
            require("overlap" in message.lower() and "frequenc" in message.lower(),
                    "Missing overlap frequency warning")
    controls = table((output / "control.tsv").read_bytes(), CONTROL)
    require(len(controls) == 2 + (post != "off"), "Unexpected control count")
    for i, requested in enumerate(["off", "off"] + ([post] if post != "off" else [])):
        row = controls[i]
        check_control(row, "primary" if i < 2 else "post-gc",
                      str(i + 1) if i < 2 else "pooled", 2000, requested)
        require(row["requested"] == requested, f"Unexpected GC mode {row}")
        close(row["raw_lambda"], 1 if requested == "off" else float(requested), "Raw control lambda")
    fit, correlation = verify_bin(table((output / "overlap.tsv").read_bytes(), BINS),
                                  read("stages/primary/original.stdout").decode(), paired)
    primary = unique(table((output / "primary.tsv").read_bytes(), OUTPUT + ["N"]))
    reference = original("primary")
    result = dict(fit=fit, post_gc=post, original_warnings=int(completed["warnings"]),
                  primary=compare_reference(reference, primary, "samplesize", False))
    second = output / "post-gc.tsv"
    require(second.exists() == (post != "off"), "Incorrect second-stage admission")
    secondary = {}
    if post != "off":
        secondary = unique(table(second.read_bytes(), OUTPUT))
        result["post"] = compare_reference(original("post-gc"), secondary, "samplesize", True)
    result["frequency_below_minimum"] = verify_values(paired, primary, reference, secondary, fit["rho"], frequency)
    return result, correlation


def run(args):
    require(sha(ARCHIVE) == ARCHIVE_SHA256, "Unexpected METAL archive checksum")
    jar_hash = sha(args.jar)
    cases, correlations = {}, {}
    with zipfile.ZipFile(ARCHIVE) as archive:
        for name in CASES:
            with tempfile.TemporaryDirectory() as directory:
                print("Original comparison", name, flush=True)
                cases[name], correlations[name] = check_case(args, archive, name, Path(directory))
    require(sha(args.jar) == jar_hash, "JAR changed during verification")
    primary = sum(case["primary"]["rows"] for case in cases.values())
    post = sum(case["post"]["rows"] for case in cases.values() if "post" in case)
    require((primary, post) == (4000, 2000), "Incomplete overlap comparisons")
    differences = [dict(case=name, stage=stage, **diff)
                   for name, case in cases.items() for stage in ("primary", "post") if stage in case
                   for diff in case[stage]["differences"]]
    if differences:
        print("WARNING. Review METAL differences before interpreting results.", differences, file=sys.stderr)
    return dict(archive_sha256=ARCHIVE_SHA256, jar_sha256=jar_hash, original_sha256=ORIGINAL_SHA256,
                primary_rows=primary, post_gc_rows=post, differences=differences, cases=cases,
                rho_comparison=correlations)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    options = parser.parse_args()
    options.jar = options.jar.resolve(strict=True)
    if Path(options.java).is_file():
        options.java = str(Path(options.java).resolve(strict=True))
    try:
        report = run(options)
    except (ValueError, subprocess.SubprocessError, OSError, KeyError) as error:
        sys.exit(f"FAIL2. METAL overlap comparison failed. {error}")
    with options.report.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
