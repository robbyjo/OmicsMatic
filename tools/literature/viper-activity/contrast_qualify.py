"""Compare every packaged t-test row with explicit formulae on GSE161368 controls."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from signature_matrix import project

PROFILES = ("cpm", "median-ratio", "hpaf-vs-kp4", "patu-vs-kp4")
MODELS = {"pooled": ("pooled_t", "pooled_p"), "Welch": ("separate_t", "welch_p"),
          "separate-fixed-df": ("separate_t", "separate_fixed_df_p")}


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def parsed(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    ids = [r["gene"] for r in rows]
    if len(ids) != len(set(ids)) or len(ids) != 25448:
        raise ValueError("Unexpected Entrez identifiers: " + str(path))
    return rows


def test_value(actual, expected, kind):
    if math.isnan(actual) or math.isnan(expected):
        return math.isnan(actual) and math.isnan(expected), 0.0
    if not math.isfinite(actual) or not math.isfinite(expected):
        return actual == expected, 0.0
    delta = abs(actual - expected)
    # These are two-sided probabilities. Include a relative check in the tails.
    if kind == "p_value":
        return delta <= 2e-12 * max(1e-12, abs(expected)), delta
    return delta <= 2e-10 * max(1, abs(expected)), delta


def compare(generated, reference):
    result, truth = parsed(generated), parsed(reference)
    if [r["gene"] for r in result] != [r["gene"] for r in truth]:
        raise ValueError("Gene order differs from the input")
    if set(result[0]) != {"gene", "statistic", "p_value"}:
        raise ValueError("Unexpected test output columns")
    models = {}
    for key, (tc, pc) in MODELS.items():
        errors = {"statistic": 0, "p_value": 0}
        maximum = {"statistic": 0., "p_value": 0.}
        for actual, expected in zip(result, truth):
            for col, ref in (("statistic", tc), ("p_value", pc)):
                equal, delta = test_value(float(actual[col]), float(expected[ref]), col)
                errors[col] += int(not equal)
                maximum[col] = max(maximum[col], delta)
        models[key] = {"disagreements": errors, "max_finite_absolute_difference": maximum}
    return {"rows": len(result), "undefined_statistics": sum(math.isnan(float(r["statistic"])) for r in result),
            "matched_models": [k for k,v in models.items() if not any(v["disagreements"].values())],
            "models": models, "output_sha256": checksum(generated), "reference_sha256": checksum(reference)}


def original_agreement(result, direct):
    a, b = parsed(result), parsed(direct)
    if [r["gene"] for r in a] != [r["gene"] for r in b]:
        raise ValueError("Original and packaged gene order differs")
    maxima = {"statistic": 0., "p_value": 0.}
    for x, y in zip(a, b):
        for col in maxima:
            ok, delta = test_value(float(x[col]),float(y[col]),col)
            if not ok:
                raise ValueError(f"Original and packaged {col} differ for gene {x['gene']}: {x[col]} vs {y[col]}")
            maxima[col] = max(maxima[col],delta)
    return {"genes": len(a), "max_finite_absolute_difference": maxima, "direct_sha256": checksum(direct)}


def run(args):
    args.output.mkdir()
    direct_version = (args.direct / "version.txt").read_text().strip()
    if direct_version != args.release:
        raise ValueError("Direct reference version differs from the requested R release")
    engines = ["ttest", "ttest-original"] if args.original else ["ttest"]
    matches = set(MODELS)
    result = {}
    for profile in PROFILES:
        data = args.inputs / profile
        reports = {}
        for engine in engines:
            dest = args.output / (profile + "-" + engine)
            command = [args.java, "-Xmx1g", "-jar", args.jar, "viper-activity", engine,
                       "--expression", data / "expression.tsv", "--groups", data / "groups.tsv",
                       "--group1", "GLS", "--group2", "MOS", "--out", dest]
            if engine == "ttest-original":
                command += ["--release", args.release, "--rscript", args.rscript]
                if args.library:
                    command += ["--library", args.library]
            with (args.output / (dest.name + ".log")).open("xb") as log:
                subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT, timeout=900)
            report = compare(dest / "signature.tsv", data / "reference.tsv")
            report["direct_original"] = original_agreement(dest / "signature.tsv", args.direct / (profile + ".tsv"))
            matrix = args.output / (dest.name + "-signature.tsv")
            count, omitted = project(dest / "signature.tsv", matrix, "GLS_minus_MOS")
            with matrix.open() as stream:
                projected = list(csv.DictReader(stream, delimiter="\t"))
            raw = parsed(dest / "signature.tsv")
            expected = [(r["gene"], r["statistic"]) for r in raw if math.isfinite(float(r["statistic"]))]
            if [(r["gene"], r["GLS_minus_MOS"]) for r in projected] != expected or count + omitted != len(raw):
                raise ValueError("Signed enrichment input differs from the finite gene statistics")
            report["finite_signature"] = {"genes": count, "omitted": omitted, "sha256": checksum(matrix)}
            matches.intersection_update(report["matched_models"])
            reports[engine] = report
        result[profile] = reports
    report = {"status": "PASS" if args.expect in matches else "DISCREPANCY",
              "common_models": sorted(matches), "expected_model": args.expect,
              "jar_sha256": checksum(args.jar), "engines_tested": engines,
              "original_adapter_executed": args.original, "direct_R_release": direct_version, "comparison": result,
              "scripts": {n: checksum(Path(__file__).with_name(n)) for n in
                          ("contrast_direct.R","contrast_prepare.R","contrast_qualify.py","contrast_references.py","contrast_sensitivity.R","signature_matrix.py")}}
    with args.report.open("x") as stream:
        json.dump(report,stream,indent=2)
        stream.write("\n")
    if report["status"] != "PASS":
        raise ValueError("The requested variance model failed one or more complete comparisons. See " + str(args.report))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("inputs","output","jar","report","direct"):
        p.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    p.add_argument("--expect", choices=MODELS, required=True)
    p.add_argument("--original", action="store_true", help="Also use your own authorized R installation")
    p.add_argument("--library", type=Path)
    p.add_argument("--release", default="1.6.1")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--java", default="java")
    run(p.parse_args())
