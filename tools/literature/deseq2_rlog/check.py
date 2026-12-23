"""Verify the rlog implementation on a pinned, reusable public-data comparison."""
import argparse
import csv
import hashlib
import json
import math
import runpy
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PINS = ROOT / "docs/literature/deseq2-rlog/REFERENCES.json"
REFERENCE = HERE / "reference.R"
CASES = ("P046", "airway", "local", "mean", "matrix", "frozen")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter="\t")


def prepare(dataset, target, rscript):
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    prior = ROOT / pins["prior_reference_manifest"]
    if sha(prior) != pins["prior_reference_sha256"]:
        raise ValueError("Restore the pinned 4DN import and roster")
    target.mkdir(parents=True)
    helpers = runpy.run_path(str(HERE.parent / "limma_batch/check.py"))
    helpers["prepare"](dataset, json.loads(prior.read_text(encoding="utf-8")), target, rscript)
    airway = pins["airway"]
    helpers["unpack"](dataset / "airway_1.32.0.tar.gz", airway, [
        (key, Path(key).name, airway["members"][key]["sha256"])
        for key in ("airway/data/airway.RData", "airway/inst/extdata/sample_table.csv")
    ], target)
    subprocess.run([rscript, "--vanilla", REFERENCE], cwd=target, check=True)


def difference(a, b):
    if a == b:
        return 0.
    result = abs(float(a)-float(b))
    if not math.isfinite(result):
        raise ValueError(f"Nonfinite or mismatched values {a} and {b}")
    return result


def compare(source, output, bridge):
    prior = float((source / "variance.txt").read_text())
    actual = float(next(rows(output / "prior.tsv"))["beta_prior_var"])
    prior_error = difference(actual, prior)
    if prior_error > 1e-9:
        raise ValueError(f"Prior changed {prior} to {actual}")
    if (source / "factors.tsv").exists():
        for a, b in zip(rows(source / "factors.tsv"), rows(output / "size-factors.tsv"), strict=True):
            if a["sample"] != b["sample"] or difference(a["size_factor"], b["size_factor"]) > 1e-12:
                raise ValueError("Size factor mismatch")
    maximum = converged = cap = intercept = dispersion = replay_change = 0.
    zero = limits = affected = entries = genes = changed_rows = 0
    native_limits = output / "last-iterate.tsv"
    native = rows(native_limits) if native_limits.is_file() else iter(())
    tables = [source / "expected.tsv", output / "rlog.tsv", source / "iterations.tsv", output / "fit.tsv",
              source / "intercepts.tsv", output / "intercepts.tsv", source / "dispersions.tsv", output / "dispersions.tsv"]
    for a, b, expected, fit, left, right, da, db in zip(*(rows(path) for path in tables), strict=True):
        genes += 1
        if list(a) != list(b) or a["feature_id"] != b["feature_id"]:
            raise ValueError("Matrix identity or order changed")
        gene = a["feature_id"]
        if any(item["gene"] != gene for item in (expected, fit, left, right, da, db)):
            raise ValueError("Gene order changed")
        it = int(expected["iterations"])
        if it != int(fit["iterations"]):
            raise ValueError(f"Iteration count changed for {gene}, {it} vs {fit['iterations']}")
        limit = it == 100
        status = ("masked" if source.name == "frozen" else "all_zero") if not it else (
            "iteration_limit" if limit else "ok")
        if fit["status"] != status or fit["source"] != ("DESeq2" if bridge and limit else "Java"):
            raise ValueError(f"Incorrect fit status for {gene}")
        samples = list(a)[1:]
        errors = [difference(a[k], b[k]) for k in samples]
        row_error = max(errors)
        da_error = difference(left["intercept"], right["intercept"])
        if not limit or bridge:
            if max(da_error, row_error) > 1e-8:
                raise ValueError(f"Expression or intercept mismatch on {gene}: {row_error}, {da_error}")
        if bridge and limit:
            raw = next(native)
            if raw["gene"] != gene:
                raise ValueError("Unmatched native estimate")
            change = max(difference(raw[s], b[s]) for s in samples)
            if difference(change, fit["max_abs_change"]) > 1e-12:
                raise ValueError("Incorrect replay difference")
            replay_change = max(replay_change, change)
            changed_rows += change > 1e-8
        error = difference(da["dispersion"], db["dispersion"])
        if error > 1e-9:
            raise ValueError(f"Fitted dispersion mismatch on {gene}: {error}")
        dispersion = max(dispersion, error)
        intercept = max(intercept, da_error)
        maximum = max(maximum, row_error)
        if limit:
            cap = max(cap, row_error)
            limits += 1
        elif it:
            converged = max(converged, row_error)
        else:
            zero += 1
            if any(float(b[k]) != 0 for k in samples):
                raise ValueError(f"Nonzero result for omitted row {gene}")
        entries += len(errors)
        affected += sum(x > 1e-8 for x in errors)
    if not genes or next(native, None) is not None or native_limits.exists() != bool(bridge and limits):
        raise ValueError("Incomplete reference or replay tables")
    if limits and "fit limit" not in (output / "WARNINGS.md").read_text(encoding="utf-8"):
        raise ValueError("Missing fit warning")
    return dict(genes=genes, entries=entries, zero=zero, iteration_limit=limits, max_expression_error=maximum,
                entries_above_1e_8=affected, max_converged_error=converged, max_limit_error=cap,
                max_intercept_error=intercept, max_dispersion_error=dispersion, prior=prior,
                prior_error=prior_error, max_replay_change=replay_change, replay_rows_above_1e_8=changed_rows)


def verify(args):
    root = args.reference.resolve(strict=True)
    out = args.out.resolve()
    out.mkdir(parents=True)
    jar = args.jar.resolve(strict=True)
    report = dict(jar_sha256=sha(jar), reference_script_sha256=sha(REFERENCE), verifier_sha256=sha(Path(__file__)),
                  source_pins=sha(PINS), cases={}, inputs={}, tables={})
    for name in CASES:
        source = root / name
        report["inputs"][name] = {p.name: sha(p) for p in sorted(source.iterdir()) if p.is_file()}
        for bridge in (False, True):
            if bridge and name == "frozen":
                continue
            label = name + ("-fit" if bridge else "-native")
            result = out / label
            cmd = [args.java, "-jar", jar, "deseq2-normalize", "rlog", "--out", result, "--no-log",
                   "--no-config", "--counts", "counts.tsv"]
            if bridge:
                method = dict(local="local", mean="mean", matrix="mean").get(name, "parametric")
                cmd += ["--fit", method, "--rscript", args.rscript]
                if name == "local":
                    cmd += ["--type", "poscounts"]
                if name == "airway":
                    cmd += ["--groups", "groups.tsv"]
            else:
                cmd += ["--dispersions", "dispersions.tsv"]
            if name == "matrix":
                cmd += ["--normalization-factors", "normalization-factors.tsv"]
            elif not bridge or name == "mean":
                cmd += ["--factors", "factors.tsv"]
            if name in ("mean", "frozen"):
                cmd += ["--beta-prior-var", (source / "variance.txt").read_text().strip()]
            if name == "frozen":
                cmd += ["--intercepts", "training.tsv"]
            subprocess.run(cmd, cwd=source, check=True)
            report["cases"][label] = compare(source, result, bridge)
            report["tables"][label] = {p.name: sha(p) for p in sorted(result.glob("*.tsv"))}
            print(label, report["cases"][label], flush=True)
    (out / "checked.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--java", default="java")
    parser.add_argument("--dataset", type=Path, help="Create a new reference directory from the source data")
    parser.add_argument("--jar", type=Path, help="Verify this package against the reference")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if bool(args.jar) != bool(args.out) or not (args.dataset or args.jar):
        parser.error("Supply --dataset to prepare inputs and/or --jar with --out to check a package")
    if args.dataset:
        prepare(args.dataset.resolve(), args.reference.resolve(), args.rscript)
    if args.jar:
        verify(args)


if __name__ == "__main__":
    main()
