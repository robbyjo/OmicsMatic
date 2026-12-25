"""Compare native dispersion trends and every transformed count with check.R."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess


def rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.reader(handle, delimiter="\t")


def compare(expected, actual, genes=False):
    left, right = rows(expected), rows(actual)
    header = next(left)
    assert header == next(right)
    peak = [0.0] * (len(header) - 1)
    number = missing = iterations = 0
    for a, b in zip(left, right, strict=True):
        assert len(a) == len(b) == len(header) and a[0] == b[0]
        number += 1
        if genes and a[2] == "NA":
            assert a[2:] == b[2:] == ["NA", "NA"] and float(a[1]) == float(b[1]) == 0
            missing += 1
            continue
        for i, (x, y) in enumerate(zip(a[1:], b[1:])):
            delta = abs(float(x) - float(y))
            assert math.isfinite(delta)
            peak[i] = max(peak[i], delta)
            if genes:
                if i == 0:
                    assert math.isclose(float(x), float(y), abs_tol=1e-10, rel_tol=1e-12)
                if i == 2:
                    iterations += int(delta > 0)
                    assert 1 <= int(y) <= 100
    assert number > 0
    if genes:
        return dict(genes=number, zero=missing, max_mean_error=peak[0],
                    max_dispersion_error=peak[1], iteration_differences=iterations)
    return dict(rows=number, columns=len(peak), values=number*len(peak), max_error=max(peak))


def check(args, label, mode, options, expression, estimates, trend=None):
    real = label == "epicc"
    source = args.reference / ("epicc-ref" if real else "ctrl")
    counts = source / ("counts.tsv" if real else "raw.tsv")
    out = args.out / label
    cmd = [args.java, "-Xmx2g", "-jar", args.jar, "deseq2-normalize", "vst",
           "--counts", counts, "--engine", "native", "--fit", mode, "--out", out,
           "--no-log", "--no-config", *options]
    subprocess.run(cmd, check=True, cwd=source)
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"] == 0
    results = compare(source/expression, out/"vst.tsv")
    results.update(compare(source/estimates, out/"gene-dispersions.tsv", True))
    if label == "fast":
        assert list(rows(source/"subset.tsv")) == list(rows(out/"fit-rows.tsv"))
    assert [x[0] for x in rows(out/"fit-rows.tsv")] == [x[0] for x in rows(source/estimates)]
    factors = "factors.tsv" if real else ("poscounts.tsv" if label == "positive" else "ratio.tsv")
    results["max_factor_error"] = compare(source/factors, out/"size-factors.tsv")["max_error"]
    if trend:
        a, b = list(rows(source/trend)), list(rows(out/"trend.tsv"))
        assert a[0] == b[0] and len(a) == len(b) > 1
        assert [x[:2] for x in a] == [x[:2] for x in b]
        results["max_coefficient_error"] = max(abs(float(x[2])-float(y[2])) for x,y in zip(a[1:],b[1:]))
    print(label, results, flush=True)
    return results


def investigate(source, out):
    """Re-evaluate discrepant genes with common fitted means and R size factors.

    Sum log-likelihood differences term by term to avoid subtracting large totals.
    These diagnostics are independent of the Java optimizer.
    """
    factors = [float(r[1]) for r in list(rows(source/"factors.tsv"))[1:]]
    groups = [r[1] for r in list(rows(source/"groups.tsv"))[1:]]
    levels = {g: [i for i,x in enumerate(groups) if x == g] for g in sorted(set(groups))}
    flags = {}
    for a,b in zip(rows(source/"epicc-genes.tsv"),rows(out/"gene-dispersions.tsv"),strict=True):
        if a[2] in ("NA","dispGeneEst"):
            continue
        x,y = float(a[2]),float(b[2])
        if abs(x-y) >= 1e-5:
            flags[a[0]] = x,y
    errors = []
    for row in rows(source/"counts.tsv"):
        if row[0] not in flags:
            continue
        counts = list(map(int,row[1:]))
        x,y = flags[row[0]]
        means = {g:math.fsum(counts[i]/factors[i] for i in ids)/len(ids) for g,ids in levels.items()}
        mu = [max(0.5,means[g]*s) for g,s in zip(groups,factors,strict=True)]

        def terms(alpha):
            r = 1/alpha
            for m,k in zip(mu,counts,strict=True):
                yield (math.lgamma(k+r) - math.lgamma(r) - k*math.log(m+r)
                       - r*math.log1p(m*alpha))
            for ids in levels.values():
                yield -0.5*math.log(math.fsum(1/(1/mu[i]+alpha) for i in ids))

        difference = abs(math.fsum(a-b for a,b in zip(terms(x),terms(y),strict=True)))
        errors.append(dict(absolute=abs(x-y), relative=abs(x-y)/x, adjusted_log_likelihood=difference))
    assert len(errors) == len(flags)
    return sorted(errors,key=lambda x:x["absolute"],reverse=True)


def run():
    if not __debug__:
        raise RuntimeError("Run without Python optimization so all checks are active")
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ["jar", "out", "reference"]:
        p.add_argument("--"+arg, required=True, type=lambda s: Path(s).resolve())
    p.add_argument("--java", default="java")
    args = p.parse_args()
    args.out.mkdir()
    cases = [
        ("mean", "mean", [], "mean.tsv", "blind-genes.tsv", "mean-trend.tsv"),
        ("parametric", "parametric", [], "parametric.tsv", "blind-genes.tsv", "parametric-trend.tsv"),
        ("grouped", "mean", ["--groups","groups.tsv","--factors","ratio.tsv"], "grouped.tsv", "grouped-genes.tsv"),
        ("fast", "parametric", ["--nsub","400"], "fast.tsv", "fast-genes.tsv"),
        ("positive", "mean", ["--type","poscounts"], "positive-mean.tsv", "positive-genes.tsv"),
        ("epicc", "parametric", ["--groups","groups.tsv"], "expected.tsv", "epicc-genes.tsv", "trend.tsv"),
    ]
    checks = {case[0]: check(args, *case) for case in cases}
    for name, result in checks.items():
        assert result["max_error"] < 1e-8
        assert result["max_factor_error"] < 1e-12
        result["all_dispersions_within_1e_5"] = result["max_dispersion_error"] < 1e-5
        if not result["all_dispersions_within_1e_5"]:
            print("WARNING: Gene-wise dispersion differences exceed 1e-5. Inspect checks.json. "
                  "Use original DESeq2 for exact intermediate estimates.", flush=True)
            assert name == "epicc"
            flags = investigate(args.reference/"epicc-ref", args.out/name)
            result["dispersion_exceptions"] = flags
            # Preserve the four known exceptions. Require agreement in the adjusted
            # objective to better than the upstream 1e-6 line-search stopping criterion.
            assert 0 < len(flags) <= 4
            assert all(x["adjusted_log_likelihood"] < 1e-6 and x["relative"] < 2e-5 for x in flags)
        assert result.get("max_coefficient_error",0) < 1e-6
    (args.out/"checks.json").write_text(json.dumps(checks, indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    run()
