"""Run typed, version-checked original scipy.stats tests on long-format observational measurements."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from importlib import metadata
import inspect
import json
import math
from pathlib import Path
import platform
import sys
import warnings

METHODS = {"mannwhitneyu": "mannwhitneyu", "levene": "levene", "ttest-ind": "ttest_ind",
           "ttest-rel": "ttest_rel", "f-oneway": "f_oneway", "kruskal": "kruskal", "wilcoxon": "wilcoxon"}
VERSIONS = ("1.8.0", "1.10.0", "1.10.1", "1.11.4")
PAIRED = {"ttest-rel", "wilcoxon"}
TWO = PAIRED | {"ttest-ind", "mannwhitneyu"}
OPTIONS = {
    "alternative": TWO, "calculation": {"wilcoxon", "mannwhitneyu"},
    "continuity": {"wilcoxon", "mannwhitneyu"}, "zero_method": {"wilcoxon"},
    "center": {"levene"}, "proportion_to_cut": {"levene"}, "equal_variance": {"ttest-ind"},
}


class TestParser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def parameters():
    parser = TestParser(description=__doc__)
    parser.add_argument("--method", choices=METHODS, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--reference-version", choices=VERSIONS, required=True)
    parser.add_argument("--groups", required=True)
    parser.add_argument("--missing", choices=["error", "omit"], default="error")
    parser.add_argument("--alternative", choices=["two-sided", "less", "greater"])
    parser.add_argument("--calculation", choices=["auto", "exact", "asymptotic"])
    parser.add_argument("--continuity", choices=["true", "false"])
    parser.add_argument("--zero-method", choices=["wilcox", "pratt", "zsplit"])
    parser.add_argument("--center", choices=["median", "mean", "trimmed"])
    parser.add_argument("--proportion-to-cut", type=float)
    parser.add_argument("--equal-variance", choices=["true", "false"])
    args = parser.parse_args()
    groups = args.groups.split(",")
    if (len(groups) < 2 or len(set(groups)) != len(groups) or any(not g.strip() for g in groups)
            or (args.method in TWO and len(groups) != 2)):
        raise ValueError("Supply distinct nonblank --groups in test order. Two-sample methods require exactly two.")
    for key, methods in OPTIONS.items():
        if getattr(args, key) is not None and args.method not in methods:
            raise ValueError("--" + key.replace("_", "-") + " does not apply to " + args.method)
    if args.proportion_to_cut is not None and (args.center != "trimmed" or not 0 <= args.proportion_to_cut < .5):
        raise ValueError("--proportion-to-cut requires --center trimmed and a fraction from 0 up to 0.5 (exclusive).")
    return args, groups


def load_measurements(path, groups):
    rows = {}
    skipped = 0
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        records = csv.reader(stream, delimiter="\t", strict=True)
        if next(records, []) != ["feature", "group", "sample", "value"]:
            raise ValueError("Expected the tab-separated header: feature, group, sample, value.")
        for row in records:
            if len(row) != 4:
                raise ValueError(f"Unexpected column count at input line {records.line_num}.")
            feature, group, sample, value = row
            if any(not v.strip() for v in (feature, group, sample)):
                raise ValueError(f"Blank feature, group or sample at line {records.line_num}.")
            if group not in groups:
                skipped += 1
                continue
            by_group = rows.setdefault(feature, {}).setdefault(group, {})
            if sample in by_group:
                raise ValueError(f"Repeated sample {sample!r} for {feature!r}, {group!r}. Supply one value per sample.")
            if value.strip().lower() in ("", "na", "nan"):
                number = None
            else:
                try:
                    number = float(value)
                except ValueError as err:
                    raise ValueError(f"Invalid numeric observation on line {records.line_num}: {value!r}.") from err
                if not math.isfinite(number):
                    raise ValueError(f"Infinite observation on line {records.line_num}. Supply a finite number or NA.")
            by_group[sample] = number
    if not rows:
        raise ValueError("No observations matched --groups. Check the case-sensitive group names.")
    return rows, skipped


def samples_for(groups, feature, paired, missing):
    groups_data = [feature.get(g, {}) for g in groups]
    absent = [g for g, records in zip(groups, groups_data) if not records]
    if absent:
        raise ValueError("No records for selected groups: " + ", ".join(absent))
    if paired and any(set(d) != set(groups_data[0]) for d in groups_data[1:]):
        raise ValueError("Paired groups have different sample IDs. Supply one row per group for every paired subject, using NA for missing values.")
    if missing == "error" and any(None in d.values() for d in groups_data):
        raise ValueError("Missing observation. Choose --missing omit or provide complete measurements.")
    if paired:
        retained = [sid for sid in groups_data[0] if all(d[sid] is not None for d in groups_data)]
        samples = [[d[sid] for sid in retained] for d in groups_data]
    else:
        samples = [[v for v in d.values() if v is not None] for d in groups_data]
    if any(not values for values in samples):
        raise ValueError("A group has no finite observations after the selected missing-value rule.")
    return samples


def scipy_arguments(args):
    kwargs = {}
    if args.alternative is not None:
        kwargs["alternative"] = args.alternative
    if args.calculation is not None:
        if args.method == "wilcoxon":
            key = "mode" if args.reference_version == "1.8.0" else "method"
            kwargs[key] = "approx" if args.calculation == "asymptotic" else args.calculation
        else:
            kwargs["method"] = args.calculation
    if args.continuity is not None:
        kwargs["correction" if args.method == "wilcoxon" else "use_continuity"] = args.continuity == "true"
    for param, name in [(args.zero_method,"zero_method"),(args.center,"center"),(args.proportion_to_cut,"proportiontocut")]:
        if param is not None:
            kwargs[name] = param
    if args.equal_variance is not None:
        kwargs["equal_var"] = args.equal_variance == "true"
    return kwargs


def table(path, header, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def main():
    args, groups = parameters()
    try:
        import numpy as np
        import scipy
        from scipy import stats
        actual = metadata.version("scipy")
        if actual != args.reference_version or scipy.__version__ != actual:
            raise RuntimeError(f"Installed scipy reports {actual} ({scipy.__version__} at import).")
    except (ImportError, OSError, RuntimeError, metadata.PackageNotFoundError) as error:
        Path("warnings.txt").write_text(f"Use --python from an environment with scipy=={args.reference_version} installed. "
                                        f"{type(error).__name__}: {error}\n", encoding="utf-8")
        return 3
    method = getattr(stats, METHODS[args.method])
    kwargs = scipy_arguments(args)
    data, skipped = load_measurements(args.input, groups)
    results, denominators, diagnostics = [], [], []
    outcomes = Counter()
    for feature, source in data.items():
        statistic, pvalue, used = None, None, {}
        try:
            samples = samples_for(groups, source, args.method in PAIRED, args.missing)
            used = dict(zip(groups, map(len, samples)))
            with warnings.catch_warnings(record=True) as source_warnings:
                warnings.simplefilter("always")
                try:
                    original = method(*samples, **kwargs)
                finally:
                    for w in source_warnings:
                        diagnostics.append((feature, "original-warning", w.category.__name__, str(w.message)))
            statistic, pvalue = float(original.statistic), float(original.pvalue)
            status = "ok" if math.isfinite(pvalue) else "undefined"
            if status == "undefined":
                diagnostics.append((feature, "undefined", "OriginalResult",
                                    "SciPy returned a non-finite p-value. Check group sizes, constancy and sufficient paired differences."))
        except (ValueError, ArithmeticError) as error:
            status = "failed"
            diagnostics.append((feature, "failed", type(error).__name__, str(error)))
        outcomes[status] += 1
        results.append((feature, status, statistic, pvalue))
        for group in groups:
            observed = source.get(group, {})
            denominators.append((feature, group, len(observed), sum(x is None for x in observed.values()), used.get(group)))
    table("tests.tsv", ["feature", "status", "statistic", "p_value"], results)
    table("group-counts.tsv", ["feature", "group", "input_rows", "missing_values", "used"], denominators)
    table("diagnostics.tsv", ["feature", "kind", "source", "message"], diagnostics)
    implementation = Path(inspect.getsourcefile(inspect.unwrap(method)))
    version = {"scipy":actual, "numpy":np.__version__, "python":platform.python_version(),
               "callable":"scipy.stats."+METHODS[args.method], "passed_kwargs":kwargs,
               "unmodified_signature":str(inspect.signature(method)), "implementation_sha256":hashlib.sha256(implementation.read_bytes()).hexdigest(),
               "groups":groups, "missing":args.missing, "paired_by_sample_id":args.method in PAIRED,
               "features":len(results), "unselected_group_rows":skipped, "outcomes":dict(outcomes)}
    Path("runtime.json").write_text(json.dumps(version, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    notices = []
    if outcomes["failed"]:
        notices.append(f"{outcomes['failed']} feature tests failed. Inspect their diagnostics.tsv entries and group-counts.tsv; correct those features and retry in a new directory. Successful features remain identified in tests.tsv.")
    if diagnostics and not outcomes["failed"]:
        notices.append("SciPy produced warnings or undefined results. Inspect diagnostics.tsv and the per-feature denominators before interpretation.")
    if args.missing == "omit" and any(row[3] for row in denominators):
        notices.append("Missing observations were omitted. Paired tests removed entire affected pairs. Review group-counts.tsv.")
    if notices:
        Path("warnings.txt").write_text("\n\n".join(notices)+"\n", encoding="utf-8")
    return 2 if outcomes["failed"] else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, csv.Error, UnicodeError) as failure:
        Path("warnings.txt").write_text(f"{type(failure).__name__}: {failure} Check --input and method options; use a new --out for retry.\n", encoding="utf-8")
        sys.exit(2)
