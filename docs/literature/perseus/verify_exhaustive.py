# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline P144 and P020 comparisons of balanced paths and seeded draws.

Run without -O. Install the Python dependencies for verify.py and PowerShell 7.
Supply p144.tsv, TMT.rtf, p020.tsv and key.gif locally as described in
../perseus.md. This verifier never calls verify.fetch or downloads study files.
"""
import argparse
import csv
import importlib.util
import itertools
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np
import scipy

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("perseus_checks", HERE / "verify.py")
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
HASHES = {
    "p144.tsv": "2c9b68dcba7a69c493a56b6192b3b15e97adb34a07a67f2899cb638b46d8af18",
    "TMT.rtf": "9d8d43c506bb66d0941307e2a13128893b0845918dea2302bcb23a42ac67df20",
    "p020.tsv": "d4bdec011b39f21612622911d0fc82b09282cc00f7a6efd59fd328e23f1bda9a",
    "key.gif": "6aaf548094ae95d3f29397727932883b9cb7372e10928e10d421eee5f83d34b8",
}
# Bound floating differences at the null-count boundary. All discrepancies,
# including those within this bound, are still counted in the report.
TAIL_TOL = 1e-9


def paths(sizes):
    """Enumerate ordered source groups and all within-source orders.

    Assign positions to destinations by round first, dropping destinations
    when full. Keep all paths, even if two yield the same unordered groups.
    """
    edges = list(itertools.accumulate(sizes, initial=0))
    sources = [range(a, b) for a, b in itertools.pairwise(edges)]
    slots = [g for i in range(max(sizes)) for g, n in enumerate(sizes) if n > i]
    for order in itertools.permutations(range(len(sizes))):
        for groups in itertools.product(*(itertools.permutations(sources[g]) for g in order)):
            dest = [[] for _ in sizes]
            for group, sample in zip(slots, itertools.chain.from_iterable(groups), strict=True):
                dest[group].append(sample)
            yield tuple(itertools.chain.from_iterable(dest))


def decisions(p, q):
    return p <= np.max(p[q <= 0.05], initial=-1.0)


def compare(rows, x, sizes, s0, orders, thresholds=None):
    t, p, adj, tails = base.scores(x, sizes, s0)
    errors = {k: base.near([r[k] for r in rows], v) for k, v in
              (("statistic", t), ("p", p), ("statistic_s0", adj), ("p_s0", tails))}
    draws = len(orders)
    # Sort a flat null distribution independently of the Java prefix counts.
    null = np.empty((draws, len(rows)))
    for i, order in enumerate(orders):
        null[i] = base.scores(x[:, order], sizes, s0)[3]
    null = null.ravel()
    assert np.isfinite(null).all() and null.min() >= 0 and null.max() <= 1
    null.sort()
    counts = np.searchsorted(null, tails, side="right")
    ranks = np.searchsorted(np.sort(tails), tails, side="right")
    q = np.minimum(1., counts / (draws * ranks))
    reference = decisions(tails, q)
    java_p = np.array([float(r["p_s0"]) for r in rows])
    java_q = np.array([float(r["q"]) for r in rows])
    assert np.all((0 <= java_q) & (java_q <= 1))
    assert all(r["pass"] in ("true", "false") for r in rows)
    calls = np.array([r["pass"] == "true" for r in rows])
    np.testing.assert_array_equal(calls, decisions(java_p, java_q))
    # Check independent decisions before accounting for tiny rank differences.
    changed = np.flatnonzero(calls != reference)
    assert not len(changed), ("disagreement with SciPy", len(changed),
                              [rows[i]["protein_id"] for i in changed[:20]])
    report = {
        "paths": draws, "max_statistic_errors": errors, "passing": int(calls.sum()),
        "reference_passing": int(reference.sum()), "different_calls": int(len(changed)),
        "different_q_over_1e_10": int(np.sum(np.abs(java_q - q) > 1e-10)),
        "max_abs_q_error": float(np.abs(java_q - q).max()),
    }
    # Account for ties at the Java thresholds using exact inclusive ranks.
    levels, first, index, freq = np.unique(java_p, return_index=True, return_inverse=True,
                                           return_counts=True)
    obs = np.cumsum(freq)
    low = np.searchsorted(null, levels - TAIL_TOL, side="right")
    high = np.searchsorted(null, levels + TAIL_TOL, side="right")
    assert np.all(java_q[first] >= np.minimum(1., low / (draws * obs)) - 1e-14)
    assert np.all(java_q[first] <= np.minimum(1., high / (draws * obs)) + 1e-14)
    np.testing.assert_array_equal(java_q, java_q[first][index])
    if thresholds is not None:
        audit = base.read(thresholds)
        fields = ["p_s0", "observed_at_or_below", "null_at_or_below", "permutations", "q", "pass"]
        assert len(audit) == len(levels) and list(audit[0]) == fields
        np.testing.assert_array_equal([float(r["p_s0"]) for r in audit], levels)
        np.testing.assert_array_equal([int(r["observed_at_or_below"]) for r in audit], obs)
        assert all(int(r["permutations"]) == draws for r in audit)
        values = np.array([int(r["null_at_or_below"]) for r in audit])
        assert np.all(np.diff(values) >= 0)
        np.testing.assert_array_equal([float(r["q"]) for r in audit], java_q[first])
        np.testing.assert_array_equal(java_q[first], np.minimum(1., values / (draws * obs)))
        assert [r["pass"] for r in audit] == [rows[i]["pass"] for i in first]
        assert np.all((low <= values) & (values <= high)), "null counts outside tolerance"
        independent = np.searchsorted(null, levels, side="right")
        report.update(
            thresholds=len(audit), tied_observed_rows=int(len(rows) - len(audit)),
            null_values=len(null), different_null_counts=int(np.sum(values != independent)),
            max_abs_null_count_error=int(np.abs(values - independent).max()),
            thresholds_with_near_nulls=int(np.sum(low < high)), null_count_tail_tolerance=TAIL_TOL,
        )
    return report, calls


def check(opts, name, matrix, layout, flags, ids, x, orders, imputed=None):
    seed = 0 if name == "anova" else 7
    sizes = [3, 3, 3] if name == "anova" else [3, 3]
    s0 = 0.1 if name == "dia" else 0.
    directories = {}
    tables = {}
    for option in ("250", "all"):
        extra = ["--seed", str(seed)] if name == "dia" or option == "250" else []
        d = base.execute(opts, opts.out / "runs" / (name + "-" + option), "perseus", name,
                         matrix, layout, *flags, *extra, "--permutations", option)
        directories[option] = d
        tables[option] = base.read(d / "results.tsv")
        assert [r["protein_id"] for r in tables[option]] == ids
        assert (d / "thresholds.tsv").exists() == (option == "all")
    sampled, exact = tables["250"], tables["all"]
    for a, b in zip(sampled, exact, strict=True):
        assert all(a[k] == b[k] for k in a if k not in ("q", "pass"))
    extras = {}
    if name == "dia":
        for file in ("matrix.tsv", "imputed.tsv", "parameters.tsv"):
            contents = [(d / file).read_bytes() for d in directories.values()]
            assert contents[0] == contents[1], file
        matrix_rows = base.read(directories["all"] / "matrix.tsv")
        assert [r["protein_id"] for r in matrix_rows] == ids
        names = [r["sample"] for r in base.read(layout)]
        data = np.array([[float(r[n]) for n in names] for r in matrix_rows])
        extras["max_imputation_error"] = base.near(data, imputed)
        extras["imputations"] = len(base.read(directories["all"] / "imputed.tsv"))
        assert extras["imputations"] == 978
        extras["missing_planned_run"] = "33"
        x = data[:, [3, 4, 5, 0, 1, 2]]
    exhaustive = list(paths(sizes))
    assert len(exhaustive) == math.factorial(len(sizes)) * math.prod(map(math.factorial, sizes))
    assert all(sorted(o) == list(range(sum(sizes))) for o in exhaustive)
    numeric, selected = compare(sampled, x, sizes, s0, orders)
    full, passing = compare(exact, x, sizes, s0, exhaustive, directories["all"] / "thresholds.tsv")
    destination = base.write(
        opts.out / (name + ".tsv"), ["protein_id", "p_s0", "q_250", "q_all", "pass_250", "pass_all"],
        ([a["protein_id"], a["p_s0"], a["q"], b["q"], a["pass"], b["pass"]]
         for a, b in zip(sampled, exact, strict=True)))
    return dict(study="P020" if name == "dia" else "P144", rows=len(ids), group_sizes=sizes, s0=s0,
                seed_250=seed, imputation_seed=seed if name == "dia" else None,
                sampled=numeric, exhaustive=full, passing_both=int((passing & selected).sum()),
                only_250=int((selected & ~passing).sum()), only_all=int((passing & ~selected).sum()),
                changed_calls=int((selected != passing).sum()),
                table_sha256=base.digest(destination.read_bytes()), **extras)


def p144(opts, work, orders, result):
    with (opts.source / "p144.tsv").open(encoding="utf8", newline="") as stream:
        raw = list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))
    assert len(raw) == len({r["Protein IDs"] for r in raw}) == 9280
    flags = ["Reverse", "Potential contaminant", "Only identified by site"]
    cols = ["Reporter intensity corrected " + str(i) for i in range(1, 11)]
    fields = [*flags, "Unique peptides", *cols]
    eligible = [i for i, r in enumerate(raw)
                if not any(r[f] for f in flags) and int(r["Unique peptides"]) >= 1]
    # The complete ten-channel filter is a figure reconstruction choice.
    keep = [i for i in eligible if all(float(raw[i][c]) > 0 for c in cols)]
    assert len(eligible) == 8815 and len(keep) == 8558
    ids = list(map(str, keep))
    matrix = base.write(work / "tmt.tsv", ["Protein IDs", *fields],
                        ([str(i), *(r[k] for k in fields)] for i, r in enumerate(raw)))
    panel = base.write(work / "panel.tsv", ["sample", "group"], ((c, "panel") for c in cols))
    directory = base.execute(opts, work / "panel", "protein-groups", "tmt", matrix, panel)
    prepared = directory / "matrix.tsv"
    assert [r["protein_id"] for r in base.read(prepared)] == ids
    # Channel 1 is the pool. TMT.rtf defines the following sample assignments.
    channels = [3, 5, 7, 2, 4, 6, 8, 9, 10]
    names = [cols[i-1] for i in channels]
    groups = ["group33"] * 3 + ["control"] * 3 + ["group10"] * 3
    design = base.write(work / "comparison.tsv", ["sample", "group"], zip(names, groups))
    x = np.log2([[float(raw[i][n]) for n in names] for i in keep])
    x -= np.median(x, axis=0)
    transform = ["--transform", "log2-median"]
    result["ttest"] = check(opts, "ttest", prepared, design, transform + [
        "--first", "group33", "--second", "control"], ids, x[:, :6], orders[:250])
    result["anova"] = check(opts, "anova", prepared, design, transform, ids, x, orders[250:])
    result["p144_panel"] = dict(input_rows=len(raw), eligible=len(eligible), complete=len(keep),
                                selected_channels=channels, groups=groups)


def p020(opts, work, orders, gaussian, result):
    with (opts.source / "p020.tsv").open(encoding="utf8", newline="") as stream:
        header, *raw = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
    names = [re.search(r"_(\d+)\.raw$", s)[1] for s in header[5:]]
    assert names == "19 20 21 22 23 24 25 26 27 30 31".split()
    assert len(raw) == len({r[0] for r in raw}) == 7118
    # The supplied sample key lists an additional run 33 absent from this table.
    groups = ["CTR"] * 3 + ["TMX"] * 3 + ["STS"] * 3 + ["STS_TMX"] * 2
    design = base.write(work / "dia-design.tsv", ["sample", "group"], zip(names, groups))
    matrix = base.write(work / "dia.tsv", ["protein_id", *names],
                        ([str(i), *r[5:]] for i, r in enumerate(raw)))
    z = np.array([[float(v) if v else np.nan for v in r[5:]] for r in raw])
    z[z == 0] = np.nan
    z = np.log2(z)
    keep = np.any([np.isfinite(b).all(axis=1) for b in np.split(z, [3, 6, 9], axis=1)], axis=0)
    ids = list(map(str, np.flatnonzero(keep)))
    assert len(ids) == 7025
    imputed = z[keep, :]
    for v in imputed.T:
        missing = np.isnan(v)
        sd = np.nanstd(v, ddof=1)
        draws = np.fromiter((next(gaussian) for _ in range(missing.sum())), float)
        v[missing] = np.nanmean(v) - 2.4 * sd + 0.3 * sd * draws
    result["dia"] = check(opts, "dia", matrix, design,
                          ["--first", "TMX", "--second", "CTR"], ids, None, orders[:250], imputed)


def main():
    if not __debug__:
        raise RuntimeError("Run the verifier without Python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for key in ("jar", "source", "out"):
        parser.add_argument("--" + key, required=True, type=lambda s: Path(s).resolve())
    opts = parser.parse_args()
    opts.java = shutil.which(opts.java) or str(Path(opts.java).resolve())
    for name, digest in HASHES.items():
        if base.digest((opts.source / name).read_bytes()) != digest:
            raise ValueError("Restore the original " + name)
    opts.out.mkdir(parents=True, exist_ok=False)
    work = opts.out / "runs"
    work.mkdir()
    os.chdir(work)
    os.environ.update(TMP=str(work), TEMP=str(work), TMPDIR=str(work))
    draws = work / "draws.txt"
    subprocess.run([shutil.which("pwsh") or "powershell", "-NoProfile", "-File",
                    HERE / "draws.ps1", draws], check=True, timeout=90)
    lines = draws.read_text(encoding="utf8").splitlines()
    assert len(lines) == 100500 and lines[100000] == "1,0,3,2,4,5"
    orders = [tuple(map(int, line.split(","))) for line in lines[100000:]]
    result = dict(inputs=HASHES, numpy=np.__version__, scipy=scipy.__version__,
                  draws_sha256=base.digest(draws.read_bytes()), row_ids="zero-based data row in deposited file")
    p144(opts, work, orders, result)
    p020(opts, work, orders, map(float, lines[:100000]), result)
    with (opts.out / "summary.json").open("x", encoding="utf8", newline="\n") as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print("Verified both P144 comparisons and the P020 comparison against independent draws and paths.")


if __name__ == "__main__":
    main()
