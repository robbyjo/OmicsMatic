# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline P020 check of DIA results, signed rankings and repeated imputation."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

try:
    import numpy as np
    import scipy
    from scipy.stats import rankdata
    from verify_exhaustive import HASHES, base, compare, paths
except ImportError as error:
    print("SKIP3. Install NumPy, SciPy and openpyxl.", error, file=sys.stderr)
    sys.exit(3)

HERE = Path(__file__).resolve().parent
SEEDS = (7, 1, 13, 42, 101, 2026, -73, 301)


def prepare(opt):
    for name in ("p020.tsv", "key.gif"):
        if base.digest((opt.source / name).read_bytes()) != HASHES[name]:
            raise ValueError("Restore the original " + name)
    with (opt.source / "p020.tsv").open(encoding="utf8", newline="") as f:
        header, *raw = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
    samples = [re.search(r"_(\d+)\.raw$", s)[1] for s in header[5:]]
    assert samples == "19 20 21 22 23 24 25 26 27 30 31".split()
    assert header[0] == "Protein.Group" and len(raw) == len({r[0] for r in raw}) == 7118
    groups = ["CTR"] * 3 + ["TMX"] * 3 + ["STS"] * 3 + ["STS_TMX"] * 2
    layout = base.write(opt.out / "groups.tsv", ["sample", "group"], zip(samples, groups, strict=True))
    matrix = base.write(opt.out / "intensities.tsv", ["protein_id", *samples], ([r[0], *r[5:]] for r in raw))
    x = np.array([[float(v) if v else np.nan for v in r[5:]] for r in raw])
    x[x == 0] = np.nan
    log = np.log2(x)
    keep = np.any([np.isfinite(b).all(axis=1) for b in np.split(log, [3, 6, 9], axis=1)], axis=0)
    ids = [raw[i][0] for i in np.flatnonzero(keep)]
    assert len(ids) == 7025 and np.isnan(log[keep]).sum() == 978
    return matrix, layout, ids, log[keep], samples


def draws(opt):
    dest = opt.out / "draws.tsv"
    shell = shutil.which("pwsh")
    if not shell:
        raise FileNotFoundError("Install PowerShell 7 to compare .NET draws")
    subprocess.run([shell, "-NoProfile", "-File", HERE / "imputation_draws.ps1", dest,
                    ",".join(map(str, SEEDS)), "978"], check=True, timeout=100)
    rows = base.read(dest)
    assert [(int(r["seed"]), int(r["index"])) for r in rows] == [
        (s, j) for s in SEEDS for j in range(1, 979)]
    return np.array([float(r["value"]) for r in rows]).reshape(len(SEEDS), 978)


def fill(log, normal):
    # Replace missing observations column by column before selecting the arms.
    x = log.T.copy()
    miss = np.isnan(x)
    sd = np.nanstd(log, axis=0, ddof=1)
    j = np.nonzero(miss)[0]
    x[miss] = (np.nanmean(log, axis=0) - 2.4 * sd)[j] + .3 * sd[j] * normal
    return x.T


def column(rows, name):
    return np.array([float(r[name]) for r in rows])


def ranked(path, ids, scores, difference, p, p_s0, calls):
    rows = base.read(path)
    order = np.argsort(-scores, kind="stable")
    assert [r["protein_id"] for r in rows] == [ids[i] for i in order]
    np.testing.assert_array_equal(column(rows, "rank"), rankdata(-scores, method="min")[order])
    for key, expected in (("difference", difference), ("p", p), ("p_s0", p_s0), ("score", scores)):
        base.near(column(rows, key), expected[order])
    assert [r["pass"] for r in rows] == [str(bool(calls[i])).lower() for i in order]


def control(opt, normal):
    """A deterministic synthetic fixture chosen to exercise gains and losses."""
    import random
    rng = random.Random(353)
    samples = list("abcdef")
    layout = base.write(opt.out / "control-design.tsv", ["sample", "group"],
                        zip(samples, "AAABBB", strict=True))
    raw = []
    for i in range(72):
        center = rng.normalvariate(8, 1.2)
        shift = rng.choice([0, 0, 0, 0, 0, .3, -.4, 1., -1.1, 1.8, 2.2, 3.])
        x = [2 ** (center + (shift if j < 3 else 0) + rng.normalvariate(0, .3)) for j in range(6)]
        if i % 2 == 0:
            x[i // 2 % 6] = 0
        raw.append(x)
    ids = [f"g{i}" for i in range(len(raw))]
    matrix = base.write(opt.out / "control-input.tsv", ["protein_id", *samples],
                        ([name, *r] for name, r in zip(ids, raw, strict=True)))
    z = np.array(raw)
    z[z == 0] = np.nan
    folder = base.execute(opt, opt.out / "control", "perseus", "dia", matrix, layout,
                          "--seed", str(SEEDS[0]), "--permutations", "all",
                          "--imputation-seeds", ",".join(map(str, SEEDS[1:])))
    tests = base.read(folder / "seed-tests.tsv")
    totals = base.read(folder / "seed-summary.tsv")
    stability = base.read(folder / "seed-stability.tsv")
    assert len(tests) == len(ids) * len(SEEDS) and len(totals) == len(SEEDS)
    assert [r["protein_id"] for r in stability] == ids
    calls, checks = [], []
    for i, seed in enumerate(SEEDS):
        rows = tests[i * len(ids):(i + 1) * len(ids)]
        assert [r["protein_id"] for r in rows] == ids
        assert all(int(r["seed"]) == seed for r in rows)
        x = fill(np.log2(z), normal[i, :36])
        report, selected = compare(rows, x, [3, 3], .1, list(paths([3, 3])))
        assert report["different_q_over_1e_10"] == 0
        calls.append(selected)
        counts = dict(seed=seed, passing=int(selected.sum()), gained=int((selected & ~calls[0]).sum()),
                      lost=int((~selected & calls[0]).sum()))
        assert all(int(totals[i][k]) == v for k, v in counts.items())
        checks.append(counts)
    n = np.sum(calls, axis=0)
    np.testing.assert_array_equal(column(stability, "passes"), n)
    status = np.where(n == 0, "NEVER", np.where(n == len(SEEDS), "ALWAYS", "CHANGES"))
    np.testing.assert_array_equal([r["status"] for r in stability], status)
    assert any(r["gained"] and r["lost"] for r in checks)
    return dict(generated_rows=len(ids), changed=int((status == "CHANGES").sum()), seeds=checks)


def validate(opt):
    matrix, layout, ids, log, samples = prepare(opt)
    normal = draws(opt)
    flags = ["--first", "TMX", "--second", "CTR", "--permutations", "all", "--seed", str(SEEDS[0])]

    def run(name, *extra):
        return base.execute(opt, opt.out / name, "perseus", "dia", matrix, layout, *flags, *extra)

    folder = run("grid", "--imputation-seeds", ",".join(map(str, SEEDS)))
    other = run("modified", "--rank-by", "p-s0")
    common = ["results", "matrix", "thresholds", "parameters", "imputed", "excluded"]
    for name in common:
        f = name + ".tsv"
        assert (folder / f).read_bytes() == (other / f).read_bytes(), f
    all_tests = base.read(folder / "seed-tests.tsv")
    summary = base.read(folder / "seed-summary.tsv")
    ranges = base.read(folder / "seed-stability.tsv")
    assert [r["protein_id"] for r in ranges] == ids
    assert [int(r["seed"]) for r in summary] == list(SEEDS)
    assert len(all_tests) == len(ids) * len(SEEDS)
    missing = np.isnan(log)
    first = missing[:, 3:6].sum(axis=1)
    second = missing[:, :3].sum(axis=1)
    affected = (first + second) > 0
    np.testing.assert_array_equal(column(ranges, "imputed_first"), first)
    np.testing.assert_array_equal(column(ranges, "imputed_second"), second)
    np.testing.assert_array_equal(column(ranges, "seeds"), len(SEEDS))
    orders = list(paths([3, 3]))
    assert len(orders) == 72
    history = []
    checks = []
    for k, seed in enumerate(SEEDS):
        rows = all_tests[k * len(ids):(k + 1) * len(ids)]
        assert all(int(r["seed"]) == seed and r["primary"] == str(k == 0).lower() for r in rows)
        assert [r["protein_id"] for r in rows] == ids
        imputed = fill(log, normal[k])
        x = imputed[:, [3, 4, 5, 0, 1, 2]]
        report, selected = compare(rows, x, [3, 3], .1, orders, folder / "thresholds.tsv" if k == 0 else None)
        assert report["different_q_over_1e_10"] == 0
        a, b = np.split(x, 2, axis=1)
        diff = a.mean(axis=1) - b.mean(axis=1)
        se = np.sqrt((a.var(axis=1, ddof=1) + b.var(axis=1, ddof=1)) / 3)
        _, p, _, adjusted = base.scores(x, [3, 3], .1)
        score = diff * p
        ranks = rankdata(-score, method="min")
        for name, expected in (("difference", diff), ("se", se), ("score", score)):
            report["max_statistic_errors"][name] = base.near(column(rows, name), expected)
        np.testing.assert_array_equal(column(rows, "df"), 4)
        np.testing.assert_array_equal(column(rows, "rank"), ranks)
        if k == 0:
            mat = base.read(folder / "matrix.tsv")
            assert [r["protein_id"] for r in mat] == ids
            report["max_matrix_error"] = base.near([[r[s] for s in samples] for r in mat], imputed)
            ranked(folder / "ranked.tsv", ids, score, diff, p, adjusted, selected)
            ranked(other / "ranked.tsv", ids, diff * adjusted, diff, p, adjusted, selected)
            baseline = (diff, ranks, selected)
        d0, r0, s0 = baseline
        totals = dict(rows=len(ids), affected=affected.sum(), passing=selected.sum(),
                      gained=(selected & ~s0).sum(), lost=(~selected & s0).sum(),
                      sign_changes=(diff * d0 < 0).sum(), rank_changes=(ranks != r0).sum())
        assert summary[k]["primary"] == str(k == 0).lower()
        assert all(int(summary[k][key]) == v for key, v in totals.items())
        history.append(dict(difference=diff, se=se, p=p, q=column(rows, "q"), rank=ranks, passed=selected))
        assert report["passing"] == totals["passing"]
        checks.append(dict(seed=seed, **report) | {key: int(v) for key, v in totals.items()})

    def stack(key):
        return np.stack([trial[key] for trial in history])

    for key in ("difference", "se", "p", "q", "rank"):
        base.near(column(ranges, "min_" + key), stack(key).min(axis=0))
        base.near(column(ranges, "max_" + key), stack(key).max(axis=0))
    effects = stack("difference")
    base.near(column(ranges, "mean_difference"), effects.mean(axis=0))
    base.near(column(ranges, "sd_difference"), effects.std(axis=0, ddof=1))
    calls = stack("passed").sum(axis=0)
    np.testing.assert_array_equal(column(ranges, "passes"), calls)
    signs = (effects.min(axis=0) < 0) & (effects.max(axis=0) > 0)
    assert [r["sign_changed"] for r in ranges] == [str(bool(v)).lower() for v in signs]
    statuses = np.where(calls == 0, "NEVER", np.where(calls == len(SEEDS), "ALWAYS", "CHANGES"))
    np.testing.assert_array_equal([r["status"] for r in ranges], statuses)
    movement = np.ptp(stack("rank"), axis=0)
    assert not np.any(signs & ~affected)
    assert not np.any(np.ptp(effects, axis=0)[~affected])
    return dict(synthetic_control=control(opt, normal), input_rows=7118, available_runs=samples, missing_proteome_run="33",
                contrast="TMX minus CTR", retained=len(ids), imputed_per_fit=int(missing.sum()),
                imputed_in_contrast=int(first.sum() + second.sum()), affected=int(affected.sum()),
                comparison_rows=len(ids) * len(SEEDS), paths_per_fit=72,
                variable_selection=int((statuses == "CHANGES").sum()), sign_changes=int(signs.sum()),
                changed_rank=int((movement > 0).sum()), changed_rank_without_fill=int(((movement > 0) & ~affected).sum()),
                max_rank_span=int(movement.max()), changed_top_100=int(((stack("rank").min(axis=0) <= 100) &
                                                                      (stack("rank").max(axis=0) > 100)).sum()),
                nominal_and_modified_ranks_verified=True, seeds=checks,
                scipy=scipy.__version__, numpy=np.__version__,
                inputs={name: HASHES[name] for name in ("p020.tsv", "key.gif")})


def main():
    if not __debug__:
        raise ValueError("Run Python without -O to enable the reference checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for flag in ("jar", "source", "out"):
        parser.add_argument("--" + flag, required=True, type=lambda p: Path(p).resolve())
    args = parser.parse_args()
    args.java = shutil.which(args.java) or str(Path(args.java).resolve())
    if not args.jar.is_file():
        raise FileNotFoundError(args.jar)
    args.out.mkdir(parents=True, exist_ok=False)
    os.chdir(args.out)
    report = validate(args)
    with (args.out / "summary.json").open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")
    print("PASS. Checked all rankings, imputation seeds, statistics and decisions.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as error:
        print("SKIP3. Restore the listed dependency or public input.", error, file=sys.stderr)
        sys.exit(3)
    except (ValueError, AssertionError, OSError, KeyError, subprocess.SubprocessError) as error:
        print("FAIL2. Check original files, package and versions. Use a new directory.", repr(error), file=sys.stderr)
        raise SystemExit(2)
