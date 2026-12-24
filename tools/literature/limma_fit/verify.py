# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare packaged limma-tools against limma 3.68.5 and three public P195 tables."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

SOURCES = {
    "bulkRNA-seq.zip": "8ce6a4ea8e1ffe29c1bb2fe3a8a360be346bec2f84961de564c1181a328c17db",
    "GSE246125_limma.G4.wrt.G3.tsv.gz": "36788ec9ec95f767f2c1bbd5cfc26e4a1ba54bad21779d53607d50fb362442e6",
    "GSE246125_limma.SHH.wrt.G3.tsv.gz": "d6134168510b2099cfd40b38e78bb4c8a4c1e963d5e4c39f66aa350e45354e5f",
    "GSE246125_limma.SHH.wrt.G4.tsv.gz": "f8921fd487cc516c30cf794b882f0d8210031cc97efc2d93059f125e44b3bc6f",
}
CASES = ("all", "contrast", "weighted", "trend", "weighted_trend", "treat", "zero_threshold",
         "short", "paired", "zero_variance", "infinite", "neuron", "neuron_java_voom")


def check(test, detail):
    if not test:
        raise ValueError(str(detail))


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.reader(f, delimiter="\t")


def compare(reference, output, keys, bound=1e-7):
    expected, actual = rows(reference), rows(output)
    names = next(expected)
    check(next(actual) == names, (output, names))
    n = 0
    selected = 0
    errors = {k: 0. for k in names[keys:]}
    for a, b in zip(expected, actual, strict=True):
        check(a[:keys] == b[:keys] and len(a) == len(b) == len(names), (output, a, b))
        for k, left, right in zip(names[keys:], a[keys:], b[keys:], strict=True):
            if left in ("NA", "Inf"):
                check(left == right, (output, n, k, left, right))
                continue
            x, y = float(left), float(right)
            error = abs(x-y) / max(1., abs(x))
            check(math.isfinite(x) and error < bound, (output, n, k, x, y, error))
            errors[k] = max(errors[k], error)
            if k == "p_bh":
                check((x <= .05) == (y <= .05), (output, n, x, y))
                selected += int(y <= .05)
        n += 1
    check(n > 0, output)
    return dict(rows=n, selected=selected, max_scaled_error=errors)


def run(command, args, dest, code=0):
    result = subprocess.run([*command, *args, "--out", dest],
                            cwd=dest.parent, capture_output=True, timeout=240)
    check(result.returncode == code, (dest, result.stderr[-1300:]))
    status = json.loads((dest / "analysis-status.json").read_text())
    check(status["exit_code"] == code, status)
    if code:
        check(not list(dest.glob("*.tsv")), dest)
        marker = "SKIP3" if code == 3 else "FAIL2"
        check(marker in (dest / "WARNINGS.md").read_text() and marker.encode() in result.stderr, dest)


def fit(command, key, controls, out):
    pipeline = key == "neuron_java_voom"
    ref = controls / ("neuron" if pipeline else key)
    dest = out / key
    info = list(rows(ref / "settings.tsv"))[1]
    opts = ["fit", "--design", ref / "design.tsv", "--trend", info[0].lower()]
    summary = {}
    if pipeline:
        v = out / "voom"
        run(command, ["voom", "--counts", ref / "counts.tsv", "--design", ref / "design.tsv"], v)
        for a, b in (("expression", "logcpm"), ("weights", "weights")):
            summary[a] = compare(ref / (a+".tsv"), v / (b+".tsv"), 1, 1e-6)
        opts.extend(["--expression", v / "logcpm.tsv", "--weights", v / "weights.tsv"])
    else:
        opts.extend(["--expression", ref / "expression.tsv"])
        if (ref / "weights.tsv").exists():
            opts.extend(["--weights", ref / "weights.tsv"])
    if (ref / "contrasts.tsv").exists():
        opts.extend(["--contrasts", ref / "contrasts.tsv"])
    if info[1] != "NA":
        opts.extend(["--test", "treat", "--lfc", info[1]])
    run(command, opts, dest)
    for name in ("variance", "results", "joint"):
        f = name+".tsv"
        if name == "joint" and info[1] != "NA":
            check(not (dest / f).exists(), dest)
            continue
        summary[name] = compare(ref / f, dest / f, 2 if name == "results" else 1, 1e-6 if pipeline else 1e-7)
    return summary


def decisions(command, controls, out, family):
    d = controls / "P195"
    dest = out / family
    run(command, ["decide", "--p-values", d / "p-values.tsv", "--effects", d / "effects.tsv",
                  "--family", family], dest)
    inputs = [rows(d / (name+".tsv")) for name in ("p-values","effects",family,"q","published")]
    tests = next(inputs[0])[1:]
    for stream in inputs[1:]:
        check(next(stream)[1:] == tests, tests)
    totals = {name: dict(up=0, down=0, unchanged=0) for name in tests}
    actual = rows(dest / "decisions.tsv")
    check(next(actual) == ["feature","test","estimate","p","screen_bh","adjusted","cutoff","call"],dest)
    n = 0
    difference = 0.
    for p, b, calls, q, published in zip(*inputs, strict=True):
        check(p[0] == b[0] == q[0] == published[0] == calls[0], p[0])
        for j, test in enumerate(tests, start=1):
            row = next(actual)
            check(row[:2] == [p[0],test], (dest, n))
            check(float(row[2]) == float(b[j]) and float(row[3]) == float(p[j]), row)
            value = int(row[-1])
            check(value == int(calls[j]), (dest, n, value, calls[j]))
            totals[test][("down","unchanged","up")[value+1]] += 1
            if family == "separate":
                difference = max(difference, abs(float(row[5])-float(published[j])))
                check(abs(float(row[5])-float(q[j])) < 1e-12 and difference < 1e-12, row)
            n += 1
    check(n == 94296 and next(actual, None) is None, (dest, n))
    return dict(calls=n, by_test=totals, max_published_adjusted_error=difference if family=="separate" else None)


def negative(command, controls, out):
    ref = controls / "weighted"
    design = ref / "design.tsv"
    expr = ref / "expression.tsv"
    base = ["fit", "--expression", expr, "--design", design]
    tests = {
        "missing": (3, ["fit", "--expression", out / "absent.tsv", "--design", design]),
        "negative_weights": (2, base + ["--weights", expr]),
        "design_order": (2, ["fit", "--expression", expr, "--design", controls / "paired/design.tsv"]),
        "negative_lfc": (2, base + ["--test", "treat", "--lfc", "-1"]),
        "implicit_threshold": (2, base + ["--lfc", ".5"]),
        "bad_trend": (2, base + ["--trend", "yes"]),
        "bad_terms": (2, base + ["--contrasts", controls / "paired/contrasts.tsv"]),
        "bad_P": (2, ["decide","--p-values",expr,"--effects",expr]),
    }
    for name, (code, args) in tests.items():
        run(command, args, out / name, code)
    return {name: code for name, (code, _) in tests.items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--data", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    args.jar = args.jar.resolve()
    args.out = args.out.resolve()
    args.data = args.data.resolve()
    for filename, digest in SOURCES.items():
        with (args.data / filename).open("rb") as f:
            check(hashlib.file_digest(f,"sha256").hexdigest() == digest, filename)
    out = args.out
    out.mkdir()
    controls = out / "reference"
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("reference.R"), controls,
                    args.data / "bulkRNA-seq.zip", args.data], check=True)
    command = [args.java, "-Xmx2g", "-jar", args.jar, "limma-tools"]
    cases = {}
    for key in CASES:
        print(key, flush=True)
        cases[key] = fit(command,key,controls,out)
    checks = {k: decisions(command,controls,out,k) for k in ("separate","global","hierarchical")}
    failures = negative(command,controls,out)
    report = dict(sources=SOURCES,cases=cases,decisions=checks,negative=failures)
    (out / "comparison.json").write_text(json.dumps(report,indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
