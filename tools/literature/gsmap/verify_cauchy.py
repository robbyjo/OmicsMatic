"""Compare the original gsMap 1.73.8 Cauchy routine and a packaged OmicsMatic CLI.

Run with the Python environment described in UPSTREAM-CONTROLS.json. The generated
section data are deterministic software controls. Supply a fresh work directory.
"""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import inspect
import json
import math
import platform
import subprocess
import warnings
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
from scipy.stats import cauchy
from gsMap import cauchy_combination_test as upstream

from run_upstream import COMMIT, SOURCE_SHA256, WHEEL_SHA256, aggregate, verify_source


def group(label, values):
    return [(label, value) for value in values]


def section(groups):
    ids = ["s" + str(100000 + i) for i in range(len(groups))]
    return {"ldsc": [(spot, row[1]) for spot, row in zip(ids, groups)],
            "obs": [(spot, row[0]) for spot, row in zip(ids, groups)]}


def count_boundary(n, removed):
    baseline = [10 ** -(1 + i % 3) for i in range(n - removed)]
    return baseline + [1e-10] * removed


def fixtures():
    first = {"obs": [("a", "neural"), ("b", "n/a"), ("c", "neural"), ("unused", "outside")],
             "ldsc": [("b", .8), ("a", .11), ("c", .04), ("a", .09), ("absent", .001)]}
    second = {"obs": [("a", "vascular"), ("b", "neural"), ("c", "n/a"), ("d", "neural")],
              "ldsc": [("d", .8), ("b", .5), ("a", .2), ("c", .4)], "h5ad": True}
    strict = [.1, .01, .01, .01, .001, .001, .001, 1e-4, 1e-6]
    common = (group("equal_19", [.2] * 19) + group("equal_20", [.2] * 20) +
              group("single_zero", [0]) + group("single_one", [1]) + group("strict_equal_cutoff", strict) +
              group("strict_zero_iqr", [.1, .2, .2, .2, .2, .2, .4]) +
              group("small_branch", [1e-300, 2e-300, 3e-300]) +
              group("near_1e15", [1e-15, 2e-15, 3e-15]) +
              group("tiny", [1e-16, 2e-16, 8e-16]) +
              group("rounded_cdf", [1e-14, 2e-14, 8e-14]) +
              group("one_retained", [.1, .2, .3, .4, 1]) +
              group("zero_trimmed", [0, .1, .2, .3, .4, .5, .6, .7, .8]) +
              group("zero_retained", [0] * 20) + group("one_only_20", [1] * 20) +
              group("short_missing", [.1, None, .2]) +
              group("removed_19_of_100", count_boundary(100, 19)) +
              group("removed_20_of_100", count_boundary(100, 20)) +
              group("removed_20_of_2100", count_boundary(2100, 20)) +
              group("removed_21_of_2100", count_boundary(2100, 21)))
    no_match_bad = {"obs": [("a", "X")], "ldsc": [("z", "bad")]}
    return {
        "duplicate_obs_no_intersection": ([{"obs": [("a", "X"), ("a", "Y")], "ldsc": [("z", .4)]}],
                                           "InvalidIndexError"),
        "unmatched_bad_p_within_joined_section": ([{"obs": [("a", "X")],
                                                   "ldsc": [("a", .25), ("z", "bad")]}], "TypeError"),
        "unmatched_bad_p_only_section": ([no_match_bad], None),
        "unmatched_bad_p_and_float_section": ([no_match_bad, section([("Y", .5)])], None),
        "unmatched_bad_p_and_mixed_numeric_sections": ([no_match_bad, section([("Y", 1)]), section([("Y", .5)])], None),
        "unmatched_bad_p_and_integer_section": ([no_match_bad, section([("Y", 1)])], "TypeError"),
        "multi_section_duplicate_ldsc_and_literal_label": ([first, second], None),
        "filter_thresholds_tails_and_missing": ([section(common)], None),
        "empty_intersection": ([{"obs": [("outside", "Z")], "ldsc": [("a", .3)]}], None),
        "numeric_ldsc_spot_inference": ([{"obs": [("001", "leading_zero"), ("2", "unpadded")],
                                         "ldsc": [("001", .2), ("2", .4)]}], None),
        "duplicate_observation_names": ([{"obs": [("a", "X"), ("a", "Y")], "ldsc": [("a", .1)]}],
                                        "InvalidIndexError"),
        "missing_annotation": ([section([("X", .2), ("", .4)])], "IndexError"),
        "large_group_missing_p": ([section(group("g", [.3] * 19 + [None]))], "Exception"),
        "both_zero_and_one": ([section(group("g", [0] * 10 + [1] * 10))], "Exception"),
        "out_of_range_after_filter_fallback": ([section(group("g", [-.1] * 20))], "Exception"),
    }


def make_inputs(base, sections):
    base.mkdir(parents=True)
    paths = []
    for i, s in enumerate(sections):
        root = base / str(i)
        root.mkdir()
        lds = root / "ldsc.csv.gz"
        with gzip.open(lds, "wt", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["spot", "p"])
            writer.writerows(s["ldsc"])
        if s.get("h5ad"):
            obs = root / "section.h5ad"
            table = pd.DataFrame(s["obs"], columns=["spot", "annotation"]).set_index("spot")
            table["annotation"] = pd.Categorical(table.annotation)
            anndata.AnnData(np.zeros((len(table), 0), dtype="float32"), obs=table).write_h5ad(obs)
        else:
            obs = root / "obs.tsv"
            with obs.open("w", newline="") as stream:
                writer = csv.writer(stream, delimiter="\t")
                writer.writerow(["spot", "annotation"])
                writer.writerows(s["obs"])
        paths.append((lds, obs))
    return paths


def output_table(path):
    with gzip.open(path, "rt", newline="") as stream:
        r = csv.DictReader(stream)
        if r.fieldnames != ["annotation", "p_cauchy", "p_median"]:
            raise ValueError("Unexpected output schema " + str(r.fieldnames))
        def number(value):
            parsed = float(value) if value else float("nan")
            return None if np.isnan(parsed) else parsed
        rows = [{"annotation": row["annotation"], "p_cauchy": number(row["p_cauchy"]),
                 "p_median": number(row["p_median"])} for row in r]
    if len({r["annotation"] for r in rows}) != len(rows):
        raise ValueError("Duplicated output annotation")
    return rows


def compare_numbers(ref, actual):
    """Near-zero probabilities are compared in relative units, including the tiny-p branch."""
    if ref is None or actual is None:
        return ref is actual
    if ref == actual:
        return True
    return math.isclose(actual, ref, rel_tol=2e-13, abs_tol=0)


def filter_audit(records):
    groups = {}
    for s in records:
        mapping = dict(s["obs"])
        for spot, p in s["ldsc"]:
            if spot in mapping:
                groups.setdefault(mapping[spot], []).append(np.nan if p is None else p)
    out = {}
    for label, values in groups.items():
        p = np.array(values)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            logs = -np.log10(p)
            threshold = np.median(logs) + 3 * (np.quantile(logs, .75) - np.quantile(logs, .25))
            candidate = p[logs < threshold]
        removed = len(p) - len(candidate)
        used = 0 < removed < max(len(p) * .01, 20)
        out[label] = {"joined_p_values": len(p), "filtered_candidates": len(candidate),
                      "used_filtered_values": bool(used), "p_values_combined": len(candidate) if used else len(p)}
    return out


def qualify_case(name, sections, expected_error, workdir, jar):
    base = workdir / name
    paths = make_inputs(base, sections)
    reference = base / "original.csv.gz"
    error = None
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        try:
            aggregate(paths, "annotation", base / "original-work", reference)
        except Exception as exc:
            error = {"type": type(exc).__name__, "message": str(exc)}
    result = {"upstream_exception": error, "upstream_warnings": sorted({str(w.message) for w in seen})}
    if expected_error != (error["type"] if error else None):
        raise AssertionError((name, expected_error, error))
    if not error:
        result["original"] = output_table(reference)
        if name in ("filter_thresholds_tails_and_missing", "multi_section_duplicate_ldsc_and_literal_label"):
            result["joined_and_filtered"] = filter_audit(sections)
    if not jar:
        return result
    target = base / "packaged.csv.gz"
    cmd = ["java", "-jar", str(jar), "gsmap-cauchy", "--annotation", "annotation"]
    for pair in paths:
        cmd.extend(["--section", str(pair[0]), str(pair[1])])
    run = subprocess.run(cmd + ["--out", str(target)],
                         capture_output=True, text=True)
    (base / "java.log").write_text(run.stdout + run.stderr, encoding="utf-8")
    result["java_exit"] = run.returncode
    result["java_result_present"] = target.exists()
    if error is not None:
        result["outcomes_match"] = run.returncode != 0 and not target.exists()
        return result
    if run.returncode != 0:
        result["outcomes_match"] = False
        result["java_diagnostic"] = (run.stdout + run.stderr)[-1500:]
        return result
    rows = output_table(target)
    expected = {r["annotation"]: r for r in result["original"]}
    found = {r["annotation"]: r for r in rows}
    differences = {}
    exact = {"p_cauchy": 0, "p_median": 0}
    ordered = [r["p_cauchy"] for r in rows]
    for label in sorted(set(found) | set(expected)):
        if label not in found or label not in expected:
            differences[label] = {"expected": expected.get(label), "actual": found.get(label)}
            continue
        for key in ("p_cauchy", "p_median"):
            if expected[label][key] == found[label][key]:
                exact[key] += 1
            if not compare_numbers(expected[label][key], found[label][key]):
                differences.setdefault(label, {})[key] = [expected[label][key], found[label][key]]
    result["matching_labels"] = len(set(found) & set(expected))
    result["identical_numeric_or_missing_values"] = exact
    result["numeric_or_label_differences"] = differences
    result["java_ascending_p_cauchy"] = ordered == sorted(ordered)
    result["identical_row_order"] = [r["annotation"] for r in rows] == [r["annotation"] for r in result["original"]]
    result["outcomes_match"] = not differences and result["java_ascending_p_cauchy"]
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--report", type=Path, required=True)
    ap.add_argument("--jar", type=Path, help="Packaged OmicsMatic CLI, or omit to inspect only upstream")
    ap.add_argument("--tail-report", type=Path, help="Optional packaged CDF-TAIL.json from verify_cdf_tail.py")
    args = ap.parse_args()
    verify_source()
    args.workdir.mkdir(parents=True, exist_ok=True)
    if any(args.workdir.iterdir()) or args.report.exists():
        raise ValueError("Supply a fresh work directory and report path")
    reports = {name: qualify_case(name, sections, error, args.workdir, args.jar)
               for name, (sections, error) in fixtures().items()}
    p = [1e13, 3e13, 1e14]
    report = {"release": "1.73.8", "repository": "https://github.com/JianYang-Lab/gsMap/tree/" + COMMIT,
              "wheel_sha256": WHEEL_SHA256, "module_sha256": SOURCE_SHA256,
              "runtime": dict(python=platform.python_version(),
                              **{k: importlib.metadata.version(k) for k in ["numpy", "scipy", "pandas", "anndata", "scanpy"]}),
              "scope": "The original regional Cauchy module and configuration from the unmodified release wheel ran with their required imports. Earlier gsMap modeling stages were outside this control.",
              "source_recovery": "Install the official gsmap==1.73.8 wheel with SHA-256 verification using --no-deps. Supply the named reference library versions, including pyfiglet 1.0.2, PyYAML 6.0.2 and psutil 6.1.1. The source-pinned run_upstream.py imports the original CauchyCombinationConfig and run_Cauchy_combination without replacing either. Rerun verify_cauchy.py --jar FILE --workdir NEW_DIR --report NEW_JSON.",
              "developer_study": "DEVELOPER-STUDY.json compares region results for public paper spot-level inputs. DEVELOPER-REFERENCE-GCS.json gives their workbook recovery paths.",
              "jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest() if args.jar else None,
              "probability_comparison": {"relative_tolerance": 2e-13, "absolute_tolerance": 0,
                                         "missing_medians": "must match", "output_order": "ascending combined P, ties reported separately"},
              "scipy_cauchy_cdf_source": inspect.getsource(cauchy._cdf).strip(),
              "one_minus_scipy_cdf": {str(x): 1-cauchy.cdf(x) for x in p},
              "upstream_empty_acat": upstream.acat_test([]), "cases": reports}
    if args.jar:
        successes = [r for r in reports.values() if "original" in r]
        report["summary"] = {
            "cases": len(reports), "expected_failures": len(reports) - len(successes),
            "matching_outcomes": sum(r["outcomes_match"] for r in reports.values()),
            "annotation_rows": sum(len(r["original"]) for r in successes),
            "identical_combined_p": sum(r.get("identical_numeric_or_missing_values", {}).get("p_cauchy", 0) for r in successes),
            "identical_median_or_missing": sum(r.get("identical_numeric_or_missing_values", {}).get("p_median", 0) for r in successes),
            "ties": "Both results sort by ascending combined P. When combined P values tie, pandas quicksort and Java stable sorting can display tied annotations in different orders."
        }
    if args.tail_report:
        tail = json.loads(args.tail_report.read_text(encoding="utf-8"))
        if not args.jar or tail["jar_sha256"] != report["jar_sha256"]:
            raise ValueError("CDF tail report must match the tested JAR")
        report["direct_tail_qualification"] = {
            "artifact": args.tail_report.name,
            "sha256": hashlib.sha256(args.tail_report.read_bytes()).hexdigest(),
            "comparisons": tail["counts"],
            "forced_rounding_example": tail["study_and_boundary_examples"]["targeted_reciprocal_rounding_boundary"],
            "scope": "The ordinary CDF in this release computes 1 minus SciPy's rounded CDF. Last-bit angle differences can amplify relative tail error. Inspect the separate result ledger for each interval and each published specimen statistic."
        }
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if args.jar and not all(r["outcomes_match"] for r in reports.values()):
        raise SystemExit("Comparison differences: " + ", ".join(k for k, r in reports.items() if not r["outcomes_match"]))


if __name__ == "__main__":
    main()
