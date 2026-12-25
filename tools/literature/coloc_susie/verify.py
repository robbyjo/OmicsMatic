# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java RSS and multi-signal colocalization with the original R packages."""
import argparse
import csv
from collections import Counter
import json
import math
from pathlib import Path
import subprocess
import sys

TOL = 2e-7
ID = ("comparison", "signal1", "signal2")
H = ("h0", "h1", "h2", "h3", "h4")
HERE = Path(__file__).resolve().parent
DIRECT = HERE.parents[2] / "docs/literature/coloc-signals/reference.R"


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def run(cmd, root):
    p = subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=420)
    if p.returncode:
        raise RuntimeError((cmd, p.returncode, p.stdout[-2000:]))


def read(directory, file):
    with (directory / file).open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        rows = list(reader)
        require(reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames), file)
        require(all(None not in row and None not in row.values() for row in rows), file)
        return rows


def indexed(directory, name, key):
    rows = read(directory, name)
    result = {tuple(x[k] for k in key): x for x in rows}
    require(len(rows) == len(result), (name, "duplicate key"))
    return result


def compare(ref, java, name, key, exact, numeric):
    original, native = indexed(ref, name, key), indexed(java, name, key)
    require(original.keys() == native.keys(), (name, "ID mismatch", list(original.keys() ^ native.keys())[:4]))
    maxima = dict.fromkeys(numeric, 0.)
    for k, a in original.items():
        b = native[k]
        for col in exact:
            require(a[col] == b[col], (name, k, col, a[col], b[col]))
        for col in numeric:
            if a[col] == "NA":
                require(b[col] == "NA", (name, k, col, "expected NA"))
                continue
            x, y = float(a[col]), float(b[col])
            error = abs(x - y) / max(1., abs(x))
            require(math.isfinite(error) and error <= TOL, (name, k, col, x, y, error))
            maxima[col] = max(maxima[col], error)
    return dict(rows=len(native), maximum_scaled_errors=maxima)


def independent(original, native):
    # The three-trait panel also bypasses the Java adapter entirely.
    changes = {}
    for expected, actual, keys, fields in (
            ("susie-expected.tsv", "signals.tsv", ID, H),
            ("susie-snps.tsv", "snps.tsv", (*ID, "SNP"), ("posterior",))):
        a, b = indexed(original, expected, keys), indexed(native, actual, keys)
        require(a.keys() == b.keys(), (expected, "different IDs"))
        error = max(abs(float(r[k]) - float(b[i][k])) for i, r in a.items() for k in fields)
        require(error <= TOL, (expected, "direct R comparison failed", error))
        changes[actual] = dict(rows=len(a), max_absolute_error=error)
    return changes


def validate(ref, java, panel):
    native_status = json.loads((java / "analysis-status.json").read_text())
    require(native_status == json.loads((ref / "analysis-status.json").read_text()), "run state differs")
    require(native_status["exit_code"] == 0, native_status)
    r, = read(ref, "runtime.tsv")
    j, = read(java, "runtime.tsv")
    require(r["coloc"] in ("5.2.3", "6.0.3") and r["susieR"] == "0.14.2", r)
    require(j["engine"] == "native" and j["method"] == "susie" and not (java / "R.log").exists(), j)
    require((ref / "inputs.tsv").read_bytes() == (java / "inputs.tsv").read_bytes(), "different inputs")
    settings, = read(java, "options.tsv")
    oracle, = read(ref, "options.tsv")
    require(all(settings[k] == v for k, v in oracle.items() if k != "timeout"), (settings, oracle))
    compare(ref, java, "comparisons.tsv", ("comparison",), ("group", "trait1", "trait2", "status"), ())
    checks = {}
    for name in ("signals.tsv", "maxima.tsv"):
        checks[name] = compare(ref, java, name, ID, ("group", "nsnps", "decision"),
                               (*H, "h4_over_h3", "h4_given_h3_or_h4"))
    checks["snps.tsv"] = compare(ref, java, "snps.tsv", (*ID, "SNP"), ("group", "rank", "in_set"),
                                  ("posterior", "cumulative"))
    checks["susie-sets.tsv"] = compare(ref, java, "susie-sets.tsv", ("trait", "signal", "SNP"), (),
                                        ("purity", "coverage"))
    comparisons = read(java, "comparisons.tsv")
    eligible = indexed(java, "signals.tsv", ID)
    overlap = indexed(java, "susie-overlap.tsv", ID)
    require(eligible.keys() == overlap.keys(), "missing overlap diagnostics")
    for x in overlap.values():
        require(all(float(settings["overlap"]) <= float(x[k]) <= 1 for k in ("overlap1", "overlap2")), x)
    traits = {x["trait"] for x in read(java, "traits.tsv")}
    fits = indexed(java, "susie-fits.tsv", ("trait",))
    require({k[0] for k in fits} == traits, "trait not fit exactly once")
    groups = {x["group"] for x in comparisons if x["status"] != "OK"}
    winners = indexed(java, "maxima.tsv", ID)
    for key, x in eligible.items():
        require(abs(math.fsum(float(x[c]) for c in H) - 1) < 1e-8, key)
        group = x["group"]
        best = max(float(y["h4"]) for y in eligible.values() if y["group"] == group)
        require((key in winners) == (group not in groups and float(x["h4"]) == best), ("maximum", key))
    states = {r["comparison"]: r["status"] for r in comparisons}
    if panel == "partial":
        require(states == dict(full="OK", one_retained="OK", two_retained="OK",
                               all_trimmed="NO_RESULT", no_sets="NO_RESULT"), states)
        require(Counter(k[0] for k in eligible) == dict(full=4, one_retained=1, two_retained=2), states)
    else:
        require(set(states.values()) == {"OK"}, states)
    expected = {"three": (12, 1440), "example": (9, 4500), "partial": (7, 580)}
    require((len(eligible), checks["snps.tsv"]["rows"]) == expected[panel], checks)
    return dict(reference=r, comparisons=states, settings=settings, fits=len(fits), checks=checks,
                passing=sum(row["decision"] == "PASS" for row in eligible.values()),
                selected_variants=sum(x["in_set"] == "true" for x in read(java, "snps.tsv")))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    root = args.out.resolve()
    java, jar, rscript = (x.resolve(strict=True) for x in (args.java, args.jar, args.rscript))
    root.mkdir(parents=True, exist_ok=False)
    inputs = root / "inputs"
    run([rscript, "--vanilla", HERE / "controls.R", inputs], root)
    run([rscript, "--vanilla", DIRECT, inputs / "three"], root)
    cases = {
        "three": ("three", ["--p12", "1e-5"]),
        "example": ("example", []),
        "partial": ("partial", []),
        "inclusive": ("three", ["--p12", "1e-5", "--h4-rule", "ge"])
    }
    # P219 describes p1 and p2 as exclusive and supplies the raw ratios.
    # Preserve the fractions, avoiding dependence on rounded prose.
    g, m = 13550 / 5275301, 63976 / 5253496
    for percent in (10, 25, 50, 75):
        both = g * percent / 100
        cases[f"exclusive_{percent}"] = ("three", ["--prior-mode", "exclusive", "--p1", str(g - both),
                                                  "--p2", str(m - both), "--p12", str(both)])
    reports = {}
    for name, (panel, flags) in cases.items():
        data = inputs / panel
        traits = data / ("susie.tsv" if panel == "three" else "traits.tsv")
        command = [java, "-jar", jar, "coloc-signals", "--method", "susie", "--traits", traits,
                   "--pairs", data / "pairs.tsv", "--no-log", "--no-config", *flags]
        original, native = root / (name + "-r"), root / (name + "-java")
        run([*command, "--engine", "r", "--rscript", rscript, "--out", original], root)
        run([*command, "--engine", "native", "--out", native], root)
        reports[name] = validate(original, native, panel)
        if name == "three":
            reports[name]["direct"] = independent(data, native)
    result = dict(status="verified", tolerance=TOL, cases=reports)
    (root / "checks.json").write_bytes((json.dumps(result, sort_keys=True, allow_nan=False, indent=2)
                                        + "\n").encode())
    print("Verified", len(reports), "batches against", reports["three"]["reference"])


if __name__ == "__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
        print(f"ERROR. Colocalization verification failed. {exc}", file=sys.stderr)
        sys.exit(1)
