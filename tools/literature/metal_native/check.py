"""Compare metal-native with the archived METAL 2020-05-05 non-overlap runs.

Use Python 3.11+. This runs only the Java implementation. The separate
two-pass automatic GC checks are calculations from rounded primary rows.
"""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import NormalDist
import subprocess
import tempfile
import zipfile


ARCHIVE = (Path(__file__).resolve().parents[3] /
           "docs/literature/metal-workflow-development/qualification-evidence.zip")
ARCHIVE_SHA256 = "88e149b2db83732bf2ae65a34c08840b295eaf5bbf627440fac748dc81123c23"
ORIGINAL_SHA256 = "dc07f5b3718845c0e177a5bcd7c0f46f94b9a39b3f082e9f458fb2a8b7695a98"
INPUT = "MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND".split()
FREQUENCY = "Freq1 FreqSE MinFreq MaxFreq".split()
HET = "HetISq HetChiSq HetDf".split()
ALLELES = ["Allele1", "Allele2"]
OUTPUT = (["MarkerName"] + ALLELES + FREQUENCY +
          "Effect StdErr Weight Zscore log10P Direction".split() + HET + ["log10HetP", "metalLog10HetP", "DeclaredN"])
CONTROL = "stage study rows requested raw_lambda applied_lambda".split()
CASES = """automatic-gc-samplesize automatic-gc-stderr gene-samplesize gene-stderr
large-fractional-n public-dna public-gene samplesize-basic samplesize-post-gc
stderr-basic stderr-frequency stderr-numeric-gc stderr-post-gc""".split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(content, header):
    lines = csv.reader(io.StringIO(content.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    actual = next(lines, None)
    require(actual == header, f"Unexpected header {actual}, expected {header}")
    return [dict(zip(header, row, strict=True)) for row in lines]


def unique(rows):
    mapped = {row["MarkerName"]: row for row in rows}
    require(mapped and len(mapped) == len(rows) and "" not in mapped, "Empty or duplicate markers")
    return mapped


def original_header(scheme, frequency, post, plain):
    cols = ["MarkerName"] + ALLELES + (FREQUENCY if frequency else [])
    cols += ["Effect", "StdErr"] if scheme == "stderr" else ["Weight", "Zscore"]
    cols += ["P-value" if plain else "log(P)", "Direction"]
    if not post:
        cols += HET + ["HetPVal" if plain else "logHetP"]
    return cols + ["DeclaredN"]


def close(got, expected, where):
    require(math.isclose(float(got), expected, rel_tol=2e-10, abs_tol=2e-12),
            f"{where}: {got} vs {expected}")


def validate_native(row, scheme, has_frequency, post):
    absent = set()
    if not has_frequency:
        absent.update(FREQUENCY)
    if post:
        absent.update(HET + ["log10HetP", "metalLog10HetP"])
    absent.update(["Weight"] if scheme == "stderr" else ["Effect", "StdErr"])
    for key, value in row.items():
        if key in absent:
            require(value == "NA", f"Unexpected {key} in {row}")
        elif key not in ["MarkerName", "Direction"] + ALLELES:
            require(math.isfinite(float(value)), f"Missing or nonfinite {key} in {row}")
    z = float(row["Zscore"])
    if scheme == "stderr":
        require(float(row["StdErr"]) > 0, "Nonpositive standard error")
        close(z, float(row["Effect"]) / float(row["StdErr"]), row["MarkerName"] + " Z")
    require(float(row["log10P"]) <= 0, "log10P exceeds zero")
    close(row["log10P"], math.log10(math.erfc(abs(z) / math.sqrt(2))), row["MarkerName"] + " log10P")
    if not post:
        require(float(row["log10HetP"]) <= 0, "log10HetP exceeds zero")


def compare_reference(original, native, scheme, post, boundary=None):
    """Check at half the original printed unit, allowing one additional binary ULP."""
    require(original.keys() == native.keys(), "Different marker sets")
    errors = defaultdict(float)
    differences = []
    for marker, ref in original.items():
        actual = native[marker]
        validate_native(actual, scheme, "Freq1" in ref, post)
        for key, text in ref.items():
            if key in ["MarkerName", "Direction"] + ALLELES:
                require(actual[key] == (text or "NA"), f"{marker} {key}: {actual[key]} vs {text!r}")
                continue
            target = {"log(P)": "log10P", "P-value": "log10P",
                      "logHetP": "log10HetP", "HetPVal": "log10HetP"}.get(key, key)
            got = float(actual[target])
            if key in ("P-value", "HetPVal"):
                got = 10 ** got
            expected = Decimal(text)
            # %g omits trailing zeros. Heterogeneity and raw P use 4 significant
            # figures, DeclaredN uses 6. All other decimals have fixed precision.
            digits = {"logHetP": 4, "P-value": 4, "HetPVal": 4, "DeclaredN": 6}.get(key)
            if key == "HetDf" or (digits and expected == 0):
                require(got == float(expected), f"{marker} {key}: {got} vs {text}")
                if key == "logHetP":
                    require(float(actual["metalLog10HetP"]) == float(expected), "Historical zero mismatch")
                continue
            exponent = expected.adjusted() + 1 - digits if digits else expected.as_tuple().exponent
            tolerance = .5 * 10 ** exponent + math.ulp(float(expected))
            if key in ("logHetP", "HetPVal"):
                historical = float(actual["metalLog10HetP"])
                if key == "HetPVal":
                    historical = 10 ** historical
                require(abs(historical - float(expected)) <= tolerance,
                        f"{marker} historical {key}: {historical} vs {text}")
            error = abs(got - float(expected))
            if error > tolerance:
                require(boundary and (marker, key) == ("G845", "logHetP"),
                        f"{marker} {key}: {got} vs {text}, tolerance {tolerance}")
                # Keep the failure against the printed original. Separately require
                # agreement with an independent calculation from the two studies.
                q, log_p = boundary
                close(actual["HetChiSq"], q, marker + " reconstructed Q")
                close(got, log_p, marker + " reconstructed logHetP")
                differences.append(dict(marker=marker, column=key, original=text, java=got,
                                        java_printed=format(got, ".4g"), absolute_error=error,
                                        historical_log10_het_p=historical,
                                        historical_printed=format(historical, ".4g"),
                                        allowed_error=tolerance, independent_q=q,
                                        independent_log10_het_p=log_p))
            errors[key] = max(errors[key], error)
    return {"rows": len(original), "max_absolute_errors": dict(errors), "differences": differences}


def rounding_boundary(data, lambdas):
    # G845 has equal study sizes. Its two-study Q equals half the squared
    # difference of the signed, GC-adjusted Z statistics.
    adjusted = []
    for records, factor in zip(data, lambdas, strict=True):
        row, = [r for r in records if r["MARKER"] == "G845"]
        require(row["N"] == "10000", "G845 requires equal study weights")
        tail = NormalDist().inv_cdf(float(row["PVALUE"]) / 2)
        adjusted.append((tail if row["EFFECT"] == "-" else -tail) / math.sqrt(factor))
    q = (adjusted[0] - adjusted[1]) ** 2 / 2
    return q, math.log10(math.erfc(math.sqrt(q / 2)))


def genomic_control(squares):
    # The archived program takes the upper middle element for even counts.
    return sorted(squares)[len(squares) // 2] / 0.4549364


def check_control(row, stage, study, count, requested, raw=None):
    require((row["stage"], row["study"], int(row["rows"])) == (stage, study, count),
            f"Unexpected control row {row}")
    if requested == "auto":
        close(row["raw_lambda"], raw, "raw lambda")
        applied = max(1., raw)
    else:
        applied = 1. if requested == "off" else float(requested)
    close(row["applied_lambda"], applied, "applied lambda")
    return applied


def invoke(args, inputs, scheme, gc, post, work):
    output = work / "output"
    subprocess.run([args.java, "-jar", args.jar, "metal-native", "--scheme", scheme,
                    "--inputs", *inputs, "--gc", gc, "--post-gc", post, "--out", output],
                   cwd=work, check=True, timeout=120)
    status = json.loads((output / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0, f"Failed analysis {status}")
    require((output / "post-gc.tsv").exists() == (post != "off"), "Unexpected post-GC output")
    primary = unique(table((output / "primary.tsv").read_bytes(), OUTPUT))
    secondary = unique(table((output / "post-gc.tsv").read_bytes(), OUTPUT)) if post != "off" else {}
    controls = table((output / "control.tsv").read_bytes(), CONTROL)
    require(len(controls) == len(inputs) + int(post != "off"), "Incorrect control count")
    return primary, secondary, controls


def auto_post(seed, result, control):
    """Check GC clamp and scaling at full precision after primary METAL formatting."""
    require(seed.keys() == result.keys(), "Different automatic post-GC marker set")
    raw = genomic_control([(float(x["Effect"]) / float(x["StdErr"])) ** 2 for x in seed.values()])
    applied = check_control(control, "post-gc", "pooled", len(seed), "auto", raw)
    for marker, ref in seed.items():
        row = result[marker]
        validate_native(row, "stderr", False, True)
        require(all(row[k] == ref[k] for k in ALLELES), f"{marker} changed alleles")
        beta, se = float(ref["Effect"]), float(ref["StdErr"]) * math.sqrt(applied)
        require(row["Direction"] == ("+" if beta > 0 else "-"), f"{marker} changed direction")
        close(row["DeclaredN"], float(ref["DeclaredN"]), marker + " declared N")
        close(row["Effect"], beta, marker + " post-GC effect")
        close(row["StdErr"], se, marker + " post-GC SE")
    return {"rows": len(result), "raw_lambda": raw, "applied_lambda": applied}


def check_case(args, archive, name, work, independent_gc=None):
    def read(key):
        return archive.read(f"bundle-views/{name}/{key}")

    def settings(key):
        return {r["key"]: r["value"] for r in table(read(key), ["key", "value"])}

    request, completed = settings("REQUEST.tsv"), settings("COMPLETED.tsv")
    require(request["overlap"] == "OFF" and request["heterogeneity"] == "ON"
            and request["release"] == "2020-05-05" and request["executable_sha256"] == ORIGINAL_SHA256
            and completed["result_admitted"] == "true", "Unexpected source admission")
    scheme = request["scheme"].lower()
    studies = table(read("inputs/STUDIES.tsv"), ["study", "file", "genomic_control"])
    require([x["file"] for x in studies] == ["0000.tsv", "0001.tsv"], "Unexpected study order")
    inputs, data = [], []
    for study in studies:
        path = work / study["file"]
        source = read("inputs/" + path.name)
        path.write_bytes(source)
        inputs.append(path)
        data.append(table(source, INPUT))
    require(sum(map(len, data)) == int(completed["input_rows"]), "Missing study observations")
    parameters = [{"ON": "auto", "OFF": "off"}.get(x["genomic_control"], x["genomic_control"])
                  for x in studies]
    gc = parameters[0] if len(set(parameters)) == 1 else ",".join(parameters)
    post = request["post_genomic_control"].lower()
    if independent_gc is not None:
        gc, post = independent_gc, "auto"
        parameters = [gc] * len(inputs)
    primary, secondary, controls = invoke(args, inputs, scheme, gc, post, work)
    lambdas = []
    for i, (rows, mode) in enumerate(zip(data, parameters, strict=True)):
        raw = None
        if mode == "auto":
            if scheme == "stderr":
                squares = [(float(r["EFFECT"]) / float(r["STDERR"])) ** 2 for r in rows]
            else:
                squares = [NormalDist().inv_cdf(float(r["PVALUE"]) / 2) ** 2 for r in rows]
            raw = genomic_control(squares)
        lambdas.append(check_control(controls[i], "primary", str(i + 1), len(rows), mode, raw))

    def original(stage):
        prefix = "stages/" + stage + "/"
        require(settings(prefix + "PROCESS-FINISHED.tsv")["exit_code"] == "0", "Failed original run")
        header = original_header(scheme, request["frequency"] == "ON", stage == "post-gc",
                                 stage == "primary" and request["post_genomic_control"] != "OFF")
        result = unique(table(read(prefix + "result1.tbl"), header))
        require(len(result) == int(completed["markers"]), "Archived marker count mismatch")
        return result

    if independent_gc is not None:
        if gc == "auto":
            seed = original("primary")
            compare_reference(seed, primary, scheme, False)
        else:
            # The same two sets of 2,000 aligned markers with input GC switched off.
            mapped = [{r["MARKER"]: r for r in rows} for rows in data]
            require(primary.keys() == mapped[0].keys() == mapped[1].keys(), "Unexpected primary set")
            seed = {}
            for marker, current in primary.items():
                values = [cohort[marker] for cohort in mapped]
                weights = [1 / float(x["STDERR"]) ** 2 for x in values]
                beta = sum(float(x["EFFECT"]) * w for x, w in zip(values, weights)) / sum(weights)
                se = 1 / math.sqrt(sum(weights))
                validate_native(current, scheme, False, False)
                close(current["Effect"], beta, marker + " unadjusted estimate")
                close(current["StdErr"], se, marker + " unadjusted SE")
                seed[marker] = dict(Effect=f"{beta:.12f}", StdErr=f"{se:.12f}", Allele1="a",
                                    Allele2="c", DeclaredN="20000")
        return auto_post(seed, secondary, controls[-1])

    boundary = rounding_boundary(data, lambdas) if name == "automatic-gc-samplesize" else None
    result = {"scheme": scheme, "gc": gc, "post_gc": post, "applied_lambdas": lambdas,
              "original_warnings": int(completed["warnings"]),
              "primary": compare_reference(original("primary"), primary, scheme, False, boundary)}
    if post != "off":
        check_control(controls[-1], "post-gc", "pooled", len(primary), post)
        result["post"] = compare_reference(original("post-gc"), secondary, scheme, True)
    return result


def run(args):
    require(sha(ARCHIVE) == ARCHIVE_SHA256, "Unexpected METAL archive checksum")
    jar_hash = sha(args.jar)
    cases, independent = {}, {}
    with zipfile.ZipFile(ARCHIVE) as archive:
        for name in CASES:
            with tempfile.TemporaryDirectory() as directory:
                print("Original comparison", name, flush=True)
                cases[name] = check_case(args, archive, name, Path(directory))
        for gc in ("auto", "off"):
            with tempfile.TemporaryDirectory() as directory:
                print("Independent automatic post-GC check, input GC", gc, flush=True)
                independent[gc] = check_case(args, archive, "automatic-gc-stderr", Path(directory), gc)
    primary = sum(c["primary"]["rows"] for c in cases.values())
    post = sum(c["post"]["rows"] for c in cases.values() if "post" in c)
    require((primary, post) == (4033, 12), "Incomplete original comparisons")
    require(independent["auto"]["raw_lambda"] < 1 < independent["off"]["raw_lambda"],
            "Missing automatic GC boundary")
    require(sha(args.jar) == jar_hash, "JAR changed during verification")
    differences = [dict(case=name, stage=stage, **diff)
                   for name, case in cases.items() for stage in ("primary", "post") if stage in case
                   for diff in case[stage]["differences"]]
    if differences:
        print("WARNING. Review the printed METAL differences in the comparison report.", differences)
    return dict(jar_sha256=jar_hash, archive_sha256=ARCHIVE_SHA256, original_sha256=ORIGINAL_SHA256,
                primary_rows=primary, post_gc_rows=post, cases=cases, differences=differences,
                verified_historical_heterogeneity=primary,
                independent_post_gc=independent)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    options = parser.parse_args()
    options.jar = options.jar.resolve(strict=True)
    if Path(options.java).is_file():
        options.java = str(Path(options.java).resolve(strict=True))
    report = run(options)
    with options.report.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
