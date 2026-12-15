"""Compare packaged PCR and aggregate output with direct release 0.3.3 fixtures."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def numeric(value):
    return math.nan if value in ("", "NA", "NaN") else float(value)


def difference(a, b):
    if math.isnan(a) or math.isnan(b):
        return 0.0 if math.isnan(a) and math.isnan(b) else math.inf
    return abs(a - b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--oracle", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    prefix = [args.java, "-jar", str(args.jar), "scib-metrics"]
    report = {"pcr": [], "aggregate": []}

    def execute(op, target, options):
        return subprocess.run([*prefix, op, "--edition", "0.3.3", "--out", str(target),
                               *map(str, options), "--no-config", "--no-log"],
                              capture_output=True, text=True, encoding="utf-8", errors="replace")

    cases = json.loads((args.oracle / "pcr.json").read_text(encoding="utf-8"))
    for i, source in enumerate(cases):
        name = source["case"]
        target = args.out / f"pcr-{i:02d}"
        options = ["--pre", args.oracle / f"{name}-pre.tsv", "--post", args.oracle / f"{name}-post.tsv",
                   "--metadata", args.oracle / f"{name}-metadata.tsv", "--batch-col", "batch",
                   "--scale", str(source["scale"]).lower()]
        if source["components"] is not None:
            options.extend(["--n-components", source["components"]])
        run = execute("pcr", target, options)
        row = {"case": name, "components": source["components"], "scale": source["scale"], "exit": run.returncode}
        if run.returncode:
            row["message"] = run.stderr.strip()
        else:
            scores = dict(table(target / "scores.tsv")[1:])
            expected = [source[k] for k in ("pre_pcr", "post_pcr", "score")]
            observed = [scores[k] for k in ("pcr_pre", "pcr_post", "pcr_comparison")]
            row.update(expected=expected, observed=observed,
                       errors=[difference(numeric(a), numeric(b)) for a, b in zip(expected, observed)])
        report["pcr"].append(row)

    exact = json.loads((args.oracle / "exact_zero.json").read_text(encoding="utf-8"))
    exception = exact.get("error", exact.get("original_exception", ""))
    components = exact.get("components", exact.get("n_components"))
    assert exception.startswith("ZeroDivisionError") and components == 1
    target = args.out / "pcr-exact-zero"
    run = execute("pcr", target, ["--pre", args.oracle / "exact_zero-pre.tsv", "--post",
                 args.oracle / "exact_zero-post.tsv", "--metadata", args.oracle / "exact_zero-metadata.tsv",
                 "--batch-col", "batch", "--scale", "true", "--n-components", str(components)])
    assert run.returncode == 2 and "divides by zero" in run.stderr
    report["exact_zero"] = {"original": exception, "exit": run.returncode,
                            "zero_denominator_reported": True}

    for kind in ("mixed", "single"):
        raw = args.oracle / f"aggregate-{kind}-raw.tsv"
        for mode in ("raw", "scaled"):
            target = args.out / f"aggregate-{kind}-{mode}"
            run = execute("aggregate", target, ["--table", raw, "--scale", str(mode == "scaled").lower()])
            if run.returncode:
                raise RuntimeError(run.stderr)
            reference = table(args.oracle / f"aggregate-{kind}-{mode}.tsv")
            output = table(target / "scores.tsv")
            assert reference[0] == output[0] and reference[-1] == output[-1]
            assert len(reference) == len(output) and [r[0] for r in reference] == [r[0] for r in output]
            errors = [difference(numeric(a), numeric(b)) for i, j in zip(reference[1:-1], output[1:-1])
                      for a, b in zip(i[1:], j[1:], strict=True)]
            report["aggregate"].append({"case": kind, "mode": mode, "values": len(errors),
                                        "max_error": max(errors)})
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    failed = [r for r in report["pcr"] if r["exit"] or max(r["errors"]) > 2e-5]
    print(f'{len(cases)} PCR cases, {len(failed)} differing outcomes; {len(report["aggregate"])} aggregation cases')
    for row in failed:
        print(row)
    return int(bool(failed) or any(r["max_error"] > 1e-12 for r in report["aggregate"]))


if __name__ == "__main__":
    raise SystemExit(main())
