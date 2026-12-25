# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both native designs with independent R fits, and exercise a public technical control."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def by_id(path):
    data = rows(path)
    result = {(r["Protein"], r["Label"]): r for r in data}
    assert data and len(result) == len(data), path
    return result


def compare(path, reference, original=False, pairs=False):
    got = by_id(path)
    expected = by_id(reference)
    if pairs:
        expected = {(p, label.replace("_", "-")): row for (p, label), row in expected.items()
                    if label in ("B_A", "D_C")}
    assert got.keys() == expected.keys() and len(got) == (32 if pairs else 80)
    fields = ["log2FC", "SE", "DF", "Tvalue", "pvalue", "adj.pvalue"]
    if not original:
        fields.extend(["ci95_lower", "ci95_upper"])
    errors = {}
    for col in fields:
        delta = []
        for k, row in got.items():
            assert row["issue"] == "NA" and float(row["SE"]) > 0
            x, y = float(row[col]), float(expected[k][col])
            assert math.isfinite(x) and math.isfinite(y)
            delta.append(abs(x-y))
            tol = 0 if col == "DF" else (2e-6 if original else 2e-7)
            assert abs(x-y) <= tol*max(1, abs(y)), (path, k, col, x, y)
        errors[col] = max(delta)
    return dict(rows=len(got), max_absolute_errors=errors)


def invoke(args, name, evidence, keys, contrasts, design=None, exit_code=0):
    target = args.out/name
    cmd = [args.java, "-Xmx2g", "-jar", args.jar, "artms", "quantify-native",
           "--evidence", evidence, "--keys", keys, "--contrasts", contrasts,
           "--out", target, "--no-log", "--no-config"]
    if design:
        cmd.extend(["--design", design])
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=240)
    assert result.returncode == exit_code, (name, result.stdout[-800:], result.stderr[-800:])
    dest = target/"results"
    if exit_code:
        flag = "FAIL2" if exit_code == 2 else "SKIP3"
        assert flag in (target/"WARNINGS.md").read_text(encoding="utf-8")
        assert not dest.exists() and not (target/"msstats-input.tsv").exists()
    else:
        assert dest.is_dir()
        assert (dest/"paired-support.tsv").exists() == (design == "paired")
        assert (dest/"experiment-power.tsv").exists() == (design is None)
    return dest


def synthetic(args):
    d = args.controls
    if args.original:
        for name in ("evidence.tsv","independent-keys.tsv","paired-keys.tsv","weights.tsv"):
            assert rows(d/name) == rows(args.original/name), name
        assert (d/"pairs.txt").read_text().splitlines() == (args.original/"pairs.txt").read_text().splitlines()
    checks = {}
    for mode in ("paired", "independent"):
        for kind in ("weights", "pairs"):
            name = mode+"-"+kind
            base = invoke(args, name, d/"evidence.tsv", d/(mode+"-keys.tsv"),
                          d/("pairs.txt" if kind == "pairs" else "weights.tsv"), mode)
            assert len(rows(base/"protein-runs.tsv")) == 384
            assert len(rows(base/"processed-features.tsv")) == 768
            assert all(r["Model"] == ("subject" if mode == "paired" else "fixed")
                       for r in rows(base/"models.tsv"))
            if mode == "paired":
                support = by_id(base/"paired-support.tsv")
                assert support.keys() == by_id(base/"comparisons.tsv").keys()
                assert all(r["CompleteSubjects"] == "6" for r in support.values())
            path = base/"finite-tests.tsv"
            checks[name] = compare(path, d/(mode+"-expected.tsv"), pairs=kind=="pairs")
            if args.original:
                checks[name]["MSstats_4.8.7"] = compare(
                    path, args.original/(mode+"-msstats.tsv"), True, kind=="pairs")
    invoke(args, "missing", d/"absent", d/"paired-keys.tsv", d/"weights.tsv", "paired", 3)
    invoke(args, "invalid", d/"evidence.tsv", d/"paired-keys.tsv", d/"weights.tsv", "independent", 2)
    return checks


def benchmark(args):
    # The injection blocks here are a numerical control. They imply no biological pairing.
    assert sha(args.evidence) == "96dc192f3da4be6ac4bc3edd505e8d00c3655294a78f643fdc660f826a25a56e"
    contrast = args.out/"contrast.txt"
    contrast.write_text("UPS10-UPS5\n", encoding="utf-8")
    def fit(paired):
        name = "blocked" if paired else "independent"
        keys = args.out/(name+".tsv")
        with keys.open("w", encoding="utf-8") as f:
            f.write("RawFile\tIsotopeLabelType\tCondition\tBioReplicate\tRun\n")
            for i, num in enumerate([88, 89, 97, 98, 109, 110]):
                group = "UPS10" if i%2 else "UPS5"
                prefix = "" if paired else group+"-"
                f.write(f"QEx2_{num:06d}\tL\t{group}\t{prefix}R{i//2+1}\t{i+1}\n")
        return invoke(args, name, args.evidence, keys, contrast, "paired" if paired else None)
    control = fit(False)
    blocked = fit(True)
    estimates = rows(blocked/"protein-runs.tsv")
    assert len(estimates) == 12764
    assert len(by_id(control/"finite-tests.tsv")) == 2206
    assert len(by_id(control/"comparisons.tsv")) == 2212
    assert [(r["Protein"],r["originalRUN"],r["LogIntensities"]) for r in estimates] == [
        (r["Protein"],r["originalRUN"],r["LogIntensities"]) for r in rows(control/"protein-runs.tsv")]
    observed = {}
    for r in estimates:
        observed.setdefault(r["Protein"],{}).setdefault(r["GROUP"],{})[r["SUBJECT"]] = float(r["LogIntensities"])
    support = by_id(blocked/"paired-support.tsv")
    tests = by_id(blocked/"finite-tests.tsv")
    source = by_id(blocked/"comparisons.tsv")
    assert support.keys() == source.keys() and len(source) == 2212
    flags = {r["Protein"] for r in rows(blocked/"summaries.tsv") if r["status"]=="AFT_ITERATION_LIMIT"}
    assert len(flags)==1 and next(iter(flags)).split("|")[0]=="P02753upsedyp"
    assert all(p not in flags for p, _ in tests)
    states = {}
    for row in rows(blocked/"models.tsv"):
        status = row["Status"]
        states[status] = states.get(status, 0) + 1
    counts = [0]*4
    checked, boundaries = 0, 0
    effect_error, se_error = 0., 0.
    for k, r in support.items():
        g = observed[k[0]]
        a, b = g.get("UPS10",{}), g.get("UPS5",{})
        same = sorted(a.keys() & b.keys())
        n = len(same)
        assert n == int(r["CompleteSubjects"])
        counts[n] += 1
        if n < 2 or k[0] in flags:
            assert k not in tests
        if k not in tests or n != 3:
            continue
        # Balanced two-condition REML. Pool both residual strata at the zero-variance boundary.
        diffs = [a[i]-b[i] for i in same]
        mse = statistics.variance(diffs)/2
        ms_block = 2*statistics.variance([(a[i]+b[i])/2 for i in same])
        if ms_block <= mse:
            mse = (ms_block+mse)/2
            boundaries += 1
        expected = statistics.mean(diffs)
        est = tests[k]
        assert float(est["DF"]) == 2
        effect_error = max(effect_error, abs(float(est["log2FC"])-expected))
        se_error = max(se_error, abs(float(est["SE"])-math.sqrt(2*mse/3)))
        checked += 1
    assert checked > 1500 and effect_error < 1e-9 and se_error < 1e-6, (checked,effect_error,se_error)
    assert counts == [24,110,153,1925] and checked == 1924 and len(tests) == 2077
    assert sum(states.values()) == 2212
    return dict(iteration_limit_excluded=len(flags), model_status=states, archive="PXD002370 Ratio2", evidence_sha256=sha(args.evidence),
                protein_run_rows=len(estimates), comparisons=len(source), finite_independent=2206,
                finite_blocked=len(tests), complete_block_counts=counts, checked_balanced=checked,
                boundary_balanced=boundaries, max_effect_error=effect_error, max_se_error=se_error)


def compare_blocked(folder, reference):
    models = {r["Protein"]: r for r in rows(folder/"models.tsv")}
    native = {r["Protein"]: r for r in rows(folder/"comparisons.tsv") if r["pvalue"] != "NA"}
    upstream = {r["Protein"]: r for r in rows(reference)}
    assert len(upstream)==2078 and upstream.keys()==native.keys()
    eligible = {r["Protein"] for r in rows(folder/"finite-tests.tsv")}
    count = dict(fitted=len(native), reviewed=len(eligible), singular=0, convergence_warnings=0,
                 native_below_005=0, reference_below_005=0)
    changes, discrepancies = [], []
    fields = ("log2FC", "SE", "pvalue", "adj.pvalue")
    maximum = {k:0 for k in fields}
    for protein, row in upstream.items():
        other = native[protein]
        assert float(row["DF"]) == float(other["DF"])
        errors = {k:abs(float(row[k])-float(other[k])) for k in fields}
        assert all(math.isfinite(v) for v in errors.values())
        for k, err in errors.items():
            maximum[k] = max(maximum[k],err)
        count["singular"] += int(row["singular"] == "TRUE")
        count["convergence_warnings"] += int(row["warning"] == "TRUE")
        if max(errors["log2FC"],errors["SE"],errors["pvalue"]) > 1e-5:
            discrepancies.append(dict(protein=protein, status=models[protein]["Status"],
                                      native={k:float(other[k]) for k in fields},
                                      reference={k:float(row[k]) for k in fields}))
        if protein in eligible:
            n = float(other["adj.pvalue"]) < .05
            r = float(row["adj.pvalue"]) < .05
            count["native_below_005"] += int(n)
            count["reference_below_005"] += int(r)
            if n != r:
                changes.append(protein)
    return dict(counts=count, max_absolute_errors=maximum, changed_at_005=changes,
                differences_over_1e_5=discrepancies)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--lmer", type=Path)
    parser.add_argument("--java", default="java")
    for name in ("jar","controls","original","evidence","out"):
        parser.add_argument("--"+name, type=Path, required=name!="original")
    args = parser.parse_args()
    args.out.mkdir()
    report = dict(synthetic=synthetic(args), public=benchmark(args), missing=3, invalid=2)
    if args.lmer:
        report["lmer"] = compare_blocked(args.out/"blocked"/"results", args.lmer)
    (args.out/"checks.json").write_text(json.dumps(report,sort_keys=True,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
