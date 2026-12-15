#!/usr/bin/env python3
"""Compare the normal OmicsMatic CLI with direct R controls under explicit local runtime selections."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        while data := stream.read(1 << 20):
            h.update(data)
        return h.hexdigest()


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if not rows.fieldnames or len(set(rows.fieldnames)) != len(rows.fieldnames):
            raise ValueError(f"Invalid columns in {path}")
        return rows.fieldnames, list(rows)


def compare(expected, actual, keys, numbers=None, labels=(), atol=1e-9, rtol=1e-9):
    eh, er = table(expected)
    ah, ar = table(actual)
    fields = [h for h in eh if h not in keys and h not in labels] if numbers is None else list(numbers)
    for header in (eh, ah):
        if not set([*keys, *labels, *fields]).issubset(header):
            raise ValueError(f"Missing field for {actual}: {header}")

    def index(rows):
        def key(row):
            return tuple(row[k] if row[k] not in ("", "NA") else "NA" for k in keys)

        distinct = {key(row): row for row in rows}
        if len(distinct) != len(rows):
            raise ValueError(f"Non-unique key for {actual}")
        return distinct

    src, obs = index(er), index(ar)
    if not src or src.keys() != obs.keys():
        raise ValueError(f"Row keys differ: {actual}")
    maxima = dict.fromkeys(fields, 0.0)
    count = missing = 0

    def number(text):
        return None if text in ("", "NA", "NaN", ".") else float(text)

    for ix, row in src.items():
        other = obs[ix]
        for key in labels:
            left, right = row[key], other[key]
            if key == "significant" or (left.startswith("#") and right.startswith("#")):
                left, right = left.upper(), right.upper()
            if left != right:
                raise ValueError(f"Label mismatch {actual.name}/{ix}/{key}")
        for k in fields:
            x, y = number(row[k]), number(other[k])
            if x is None or y is None:
                if x != y:
                    raise ValueError(f"Missingness differs {actual.name}/{ix}/{k}")
                missing += 1
            else:
                if not math.isclose(x, y, abs_tol=atol, rel_tol=rtol):
                    raise ValueError(f"{actual}: {ix}/{k}: {y} vs direct {x}; tolerances {atol}/{rtol}")
                maxima[k] = max(maxima[k], abs(x - y))
                count += 1
    return {
        "rows": len(src),
        "numeric_values": count,
        "matching_missing_values": missing,
        "max_abs": maxima,
    }


def run(command, cwd, log, env, status=0):
    p = subprocess.run(
        [str(v) for v in command],
        cwd=cwd,
        env=env,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        encoding="utf-8",
        errors="replace",
    )
    log.write_text(p.stdout, encoding="utf-8")
    if p.returncode != status:
        raise ValueError(f"{log.name} returned {p.returncode}, expected {status}: {p.stdout[-1200:]}")


def verify(args, case):
    family, release = case["family"], case["version"]
    label = case["key"]
    work = args.out / label
    work.mkdir()
    oracle = (args.oracle / label) if args.oracle else work / "direct-r"
    rscript = case.get("rscript", "Rscript")
    env = dict(os.environ, LC_ALL="C", LANG="C", OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    if case.get("library"):
        env["R_LIBS_USER"] = str(case["library"])
    if not args.oracle:
        run(
            [
                rscript,
                "--vanilla",
                Path(__file__).with_name("direct.R"),
                family,
                args.inputs,
                oracle,
                release,
            ],
            work,
            work / "direct-r.log",
            env,
        )
    if (oracle / "edition.txt").read_text().splitlines()[0] != release:
        raise ValueError(f"Original release differs for {label}")
    result = {}

    def cli(name, op, flags, original=False):
        target = work / name
        opts = list(flags)
        if original:
            opts += ["--rscript", rscript, "--expected-version", release]
            if case.get("library") and family == "complexheatmap":
                opts += ["--r-library", case["library"]]
        run(
            [
                args.java,
                "-Xmx2g",
                "-jar",
                args.jar,
                family,
                op,
                *opts,
                "--out",
                target,
                "--no-config",
                "--no-log",
            ],
            work,
            work / (name + ".log"),
            env,
        )
        return target

    if family == "metafor":
        for method in ("FE", "DL", "REML"):
            for original in (False, True):
                name = method + ("-original" if original else "-native")
                dest = cli(
                    name,
                    "fit-original" if original else "fit",
                    [
                        "--input",
                        args.inputs / "bin1.tsv",
                        "--effect",
                        "yi",
                        "--se",
                        "se",
                        "--study",
                        "study",
                        "--method",
                        method,
                    ],
                    original,
                )
                result[name] = {}
                for file, keys, labels in (
                    ("coefficients", ["term"], []),
                    ("model", ["k"], []),
                    ("weights", ["row"], ["study"]),
                ):
                    result[name][file] = compare(
                        oracle / f"{method}-{file}.tsv",
                        dest / (file + ".tsv"),
                        keys,
                        labels=labels,
                        atol=2e-7 if not original else 5e-12,
                        rtol=2e-6 if not original else 5e-12,
                    )
    elif family == "qvalue":
        for estimator in ("default", "fixed085"):
            for original in (False, True):
                name = estimator + ("-original" if original else "-native")
                opts = [
                    "--input",
                    args.inputs / "pvalues.tsv",
                    "--p-column",
                    "p",
                    "--id-column",
                    "id",
                    "--lfdr-out",
                    "true",
                    "--fdr-level",
                    ".05",
                ]
                if estimator == "fixed085":
                    opts += ["--lambda", "0.85"]
                dest = cli(name, "estimate-original" if original else "estimate", opts, original)
                stats = compare(oracle / f"{estimator}-pi0.tsv", dest / "pi0.tsv", ["n"], atol=1e-10)
                q = compare(
                    oracle / f"{estimator}-rows.tsv",
                    dest / "rows.tsv",
                    ["row"],
                    ["p", "qvalue"],
                    ["id", "significant"],
                    atol=1e-10,
                )
                density = compare(
                    oracle / f"{estimator}-rows.tsv",
                    dest / "rows.tsv",
                    ["row"],
                    ["lfdr"],
                    atol=6e-4 if not original else 1e-10,
                )
                _, rows = table(dest / "rows.tsv")
                result[name] = {
                    "pi0": stats,
                    "qvalues": q,
                    "local_fdr": density,
                    "discoveries": sum(v["significant"].lower() == "true" for v in rows),
                }
                cols, inputs = table(args.inputs / "pvalues.tsv")
                if estimator == "fixed085" and "reported_qval" in cols:
                    error = max(
                        abs(float(v["reported_qval"]) - float(r["qvalue"]))
                        for v, r in zip(inputs, rows)
                    )
                    if error > 1e-12:
                        raise ValueError(f"Published q-values diverge: {error}")
                    result[name]["max_abs_vs_published_qvalue"] = error
    elif family in ("pheatmap", "complexheatmap"):
        complex_map = family == "complexheatmap"
        for original in (False, True):
            name = "original" if original else "native"
            opts = ["--matrix", args.inputs / ("atac.tsv" if complex_map else "pheat.tsv")]
            if complex_map:
                for opt, file in (
                    ("row-order", "stock-rows.txt"),
                    ("column-order", "stock-cols.txt"),
                    ("colors", "colors.tsv"),
                    ("column-annotations", "condition.tsv"),
                    ("annotation-colors", "condition-colors.tsv"),
                ):
                    opts += ["--" + opt, args.inputs / file]
                opts += ["--column-categorical", "condition"]
            dest = cli(name, "render-original" if original else "draw", opts, original)
            result[name] = {}
            for axis in ("row", "column"):
                file = axis + "-order.tsv"
                result[name][axis] = compare(oracle / file, dest / file, ["position"], [], ["id"])
            expected_header, _ = table(oracle / "matrix.tsv")
            actual_header, _ = table(dest / "matrix.tsv")
            if expected_header != actual_header:
                raise ValueError(f"Displayed columns differ in {name}")
            result[name]["matrix"] = compare(oracle / "matrix.tsv", dest / "matrix.tsv", ["id"])
            if not complex_map:
                result[name]["colors"] = compare(
                    oracle / "colors.tsv", dest / "colors.tsv", ["id"], [], expected_header[1:]
                )
            graphs = list(dest.glob("*.pdf" if original else "*.svg"))
            if len(graphs) != 1 or graphs[0].stat().st_size < 500:
                raise ValueError("Missing PDF/SVG drawing")
            result[name]["drawing_format"] = graphs[0].suffix[1:]
    elif family == "mast":
        dest = cli(
            "original",
            "fit-original",
            [
                "--assay",
                args.inputs / "logcounts.tsv.gz",
                "--cells",
                args.inputs / "cells.tsv",
                "--covariates",
                "group",
                "--factors",
                "group",
                "--reference-levels",
                "group=rest",
                "--test",
                "groupcase",
                "--scale",
                "log",
                "--method",
                "bayesglm",
                "--ebayes",
                "true",
            ],
            True,
        )
        result["component_tests"] = compare(
            oracle / "hurdle.tsv", dest / "hurdle.tsv", ["gene", "component"], atol=1e-7, rtol=1e-9
        )
        result["coefficients"] = compare(
            oracle / "coefficients.tsv",
            dest / "coefficients.tsv",
            ["gene", "component", "coefficient"],
            atol=1e-8,
        )
    elif family == "lme4":
        for name, source, link, formula in (
            ("sleep", "sleep.tsv", "gaussian", "Reaction ~ Days + late + (1 | Subject)"),
            ("admissions", "admissions.tsv", "binomial", "success ~ female + (1 | Dept)"),
            (
                "poisson",
                "epilepsy.tsv",
                "poisson",
                "events ~ post + active_post + offset(log(weeks)) + (1 | patient)",
            ),
            (
                "negative_binomial",
                "epilepsy.tsv",
                "negative-binomial",
                "events ~ post + active_post + offset(log(weeks)) + (1 | patient)",
            ),
        ):
            for original in ((False, True) if name in ("sleep", "admissions") else (True,)):
                label = name + ("-original" if original else "-native")
                opts = ["--input", oracle / source, "--formula", formula, "--family", link]
                if name == "sleep":
                    opts += ["--df-method", "satterthwaite", "--reml", "true"]
                    if original:
                        opts += ["--anova", "true"]
                else:
                    opts += ["--n-agq", "1"]
                out = cli(label, "fit-original" if original else "fit", opts, original)
                cases = [
                    ("fixed-effects", ["term"]),
                    ("random-effects", ["group", "level", "term"]),
                    ("variance-components", ["group", "term1", "term2"]),
                    ("fitted", ["row"]),
                ]
                if name == "sleep":
                    cases += [("inference", ["term"])]
                    if original:
                        cases += [("anova", ["term"])]
                if link in ("poisson", "negative-binomial"):
                    cases += [("count-inference", ["term"])]
                result[label] = {}
                for file, keys in cases:
                    result[label][file] = compare(
                        oracle / f"{name}-{file}.tsv",
                        out / f"{file}.tsv",
                        keys,
                        atol=1e-7 if original else 2e-3,
                        rtol=5e-7 if original else 1e-3,
                    )
                if name == "negative_binomial":
                    theta = float((oracle / "theta.txt").read_text())
                    runtime = json.loads((out / "runtime.json").read_text())
                    observed = float(runtime["negative_binomial_theta"])
                    if not math.isclose(theta, observed, rel_tol=1e-6):
                        raise ValueError("Negative-binomial dispersion differs")
                    result[label]["theta"] = {"direct": theta, "max_abs": abs(theta - observed)}
    else:
        raise ValueError(f"Unknown family {family}")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("jar", "inputs", "runtimes", "out"):
        parser.add_argument("--" + field, type=Path, required=True)
    parser.add_argument(
        "--oracle",
        type=Path,
        help="Reuse a checked direct-R output directory keyed by the runtime labels",
    )
    parser.add_argument("--only", help="Comma-separated runtime keys to run")
    parser.add_argument("--java", default="java")
    parser.add_argument(
        "--jobs",
        default=1,
        type=int,
        help="Number of independent historical R processes to run concurrently",
    )
    args = parser.parse_args()
    for field in ("jar", "inputs", "runtimes", "out", "oracle"):
        path = getattr(args, field)
        if path:
            setattr(args, field, path.resolve())
    args.out.mkdir(parents=True, exist_ok=False)
    cases = json.loads(args.runtimes.read_text())
    bykey = {c["key"]: c for c in cases}
    if len(bykey) != len(cases):
        raise ValueError("Duplicate runtime key")
    if args.only:
        cases = [bykey[n] for n in args.only.split(",")]
    if not 1 <= args.jobs <= 32:
        parser.error("--jobs must be in [1,32]")
    import concurrent.futures

    def one(case):
        try:
            return case["key"], verify(args, case), None
        except Exception as ex:
            return case["key"], None, str(ex)

    report = {
        "jar_sha256": sha(args.jar),
        "input_sha256": {
            n.name: sha(n)
            for n in sorted(args.inputs.iterdir())
            if n.is_file() and n.name != "source.json"
        },
        "qualified": {},
        "failures": {},
    }
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(one, case) for case in cases]
        for future in concurrent.futures.as_completed(futures):
            name, data, error = future.result()
            if error:
                report["failures"][name] = error
            else:
                report["qualified"][name] = data
            (args.out / "comparison.json").write_text(
                json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
            )
            print(name, "PASS" if error is None else error, flush=True)
    if report["failures"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
