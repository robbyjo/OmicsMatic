"""An independent finite-mixture posterior for selected small human contamMix M/N controls."""
import argparse
import csv
import hashlib
import json
import math
import statistics
from collections import defaultdict
from decimal import Decimal, localcontext
from pathlib import Path

D = Decimal


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def create_json(path, value):
    with path.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(value, out, indent=2, sort_keys=True, allow_nan=False)
        out.write("\n")


def read_counts(path, limit):
    rows = []
    footer = None
    width = None
    with path.open() as src:
        for line in src:
            parts = line.split()
            if not parts:
                continue
            if footer is not None:
                raise ValueError("Data after the original error footer")
            if parts[0] == "#error:":
                if len(parts) != 3:
                    raise ValueError("Incomplete M/N error footer")
                footer = parts[1:]
                continue
            if width is None:
                width = len(parts)
            if len(parts) != width or width < 5 or width % 2 != 1:
                raise ValueError("Inconsistent M/N matrix width")
            if len(rows) < limit:
                values = [int(s) for s in parts[1:]]
                if min(values) < 0:
                    raise ValueError("M/N counts must be nonnegative")
                rows.append(list(zip(values[::2], values[1::2])))
    if not rows or footer is None or not (0 <= D(footer[0]) <= D("0.15")):
        raise ValueError("Missing observations or unsupported invariant-site error")
    return rows, footer


def prepare(source, out):
    # Preserve source order and the source-derived error estimate. This is a test
    # conditional on the original read emissions, not a reduced-panel realignment.
    rows, footer = read_counts(source, 32)
    variants = list(zip(*rows))
    selected = [0]
    for idx, profile in enumerate(variants[1:], 1):
        if profile not in (variants[p] for p in selected):
            selected.append(idx)
        if len(selected) == 3:
            break
    if len(selected) < 3:
        raise ValueError("First 32 rows lack two distinct alternative profiles; use a different measured control")
    out.mkdir(mode=0o700)
    for count, label in ((2, "one-alternative"), (3, "two-alternatives")):
        with (out / (label + ".mn")).open("x") as stream:
            for i, row in enumerate(rows, 1):
                seq = [str(v) for h in selected[:count] for v in row[h]]
                stream.write("read" + str(i) + "\t" + " ".join(seq) + "\n")
            stream.write("#error:\t" + "\t".join(footer) + "\n")
    create_json(out / "selection.json", dict(source_sha256=sha(source), selected_indices=selected,
                rows=len(rows), selection="First 32 source M/N rows, first two distinct alternative M/N column profiles. "
                "Read names are replaced. The original rounded invariant-site error is retained."))


def emissions(rows, error):
    error = D("1e-6") if error == 0 else error
    return [[(1 - error) ** m * error ** n for m, n in row] for row in rows]


def beta_components(read_likelihoods, alpha):
    """Integrate latent assignments using the Beta and Dirichlet predictive probabilities."""
    k = len(read_likelihoods[0]) - 1
    if k not in (1, 2) or not (0 < len(read_likelihoods) <= 32) or alpha <= 0:
        raise ValueError("The oracle supports up to 32 reads, one or two alternatives and positive alpha")
    weights = {(0,) * k: D(1)}
    log_evidence = D(0)
    for t, likelihoods in enumerate(read_likelihoods):
        if len(likelihoods) != k + 1 or min(likelihoods) < 0:
            raise ValueError("Invalid likelihood vector")
        nxt = defaultdict(Decimal)
        for counts, mass in weights.items():
            foreign = sum(counts)
            # Given all previous assignments, authentic ~ Beta(1+t-foreign, 1+foreign).
            common = mass / (t + 2)
            nxt[counts] += common * (1 + t - foreign) * likelihoods[0]
            share = common * (1 + foreign) / (k * alpha + foreign)
            for j in range(k):
                updated = list(counts)
                updated[j] += 1
                nxt[tuple(updated)] += share * (alpha + counts[j]) * likelihoods[j + 1]
        total = sum(nxt.values())
        if total <= 0:
            raise ValueError("Zero model evidence")
        log_evidence += total.ln()
        weights = {counts: mass / total for counts, mass in nxt.items()}
    n = len(read_likelihoods)
    components = [D(0)] * (n + 1)
    for counts, mass in weights.items():
        components[n - sum(counts)] += mass
    return components, log_evidence


def beta_cdf(weights, x):
    # For integer shape parameters the incomplete beta CDF is a binomial tail.
    n = len(weights)
    tail = D(0)
    result = D(0)
    for j in range(n, 0, -1):
        a = x ** j if x else D(0)
        b = (1 - x) ** (n-j) if n > j else D(1)
        tail += math.comb(n,j) * a * b
        result += weights[j-1] * tail
    return result


def exact(read_likelihoods, alpha):
    weights, evidence = beta_components(read_likelihoods, alpha)
    n = len(read_likelihoods)
    mean = sum(w*(a+1) for a,w in enumerate(weights)) / (n+2)
    quantiles = []
    for p in (D("0.025"), D("0.5"), D("0.975")):
        lo, hi = D(0), D(1)
        for _ in range(72):
            mid = (lo + hi) / 2
            if beta_cdf(weights,mid) < p:
                lo = mid
            else:
                hi = mid
        quantiles.append(float((lo+hi)/2))
    return dict(mean=float(mean), quantiles=quantiles, log_evidence=float(evidence))


def selftest():
    eps = D("1e-45")
    # A flat read likelihood leaves authentic uniform for either prior on the contaminant mix.
    for alpha in (D("0.1"), D("2")):
        w, ev = beta_components([[D(1), D(1), D(1)]] * 7, alpha)
        assert abs(ev) < eps and abs(beta_cdf(w,D("0.37"))-D("0.37")) < eps
        # One read yields a linear marginal likelihood 3a + (1-a), with analytic mean 7/12.
        r = exact([[D(3), D(1)]],alpha)
        assert abs(r["mean"] - 7/12) < 1e-15
    # Two reads favor different alternatives; integrate the quadratic
    # (a+u(1-a))*(a+(1-u)(1-a)) with u~Beta(alpha,alpha).
    for alpha in (D("0.1"), D("2")):
        w, ev = beta_components([[D(1),D(1),D(0)],[D(1),D(0),D(1)]],alpha)
        cross = alpha / (2 * (2*alpha+1))
        norm = D(1)/2 + cross/3
        expected_mean = (D(1)/3 + cross/12)/norm
        assert abs(ev.exp()-norm) < eps and abs(sum((a+1)*v for a,v in enumerate(w))/4-expected_mean) < eps
    print("Verified the uniform, single-alternative and independent two-alternative moment identities.")

def evaluate(count_file, trace_file, alpha, expected_chains, expected_iterations):
    rows, footer = read_counts(count_file,33)
    like = emissions(rows,D(footer[0]))
    ref = exact(like,alpha)
    floats = [tuple(map(float,row)) for row in like]
    patterns = {}
    for row in floats:
        patterns[row] = patterns.get(row,0) + 1
    chains = defaultdict(list)
    max_log_error = 0.0
    with trace_file.open(newline="") as f:
        for row in csv.DictReader(f,delimiter="\t"):
            sid = int(row["chain"])
            a = float(row["authentic"])
            p = [a] + [float(row["contaminant_" + str(j)]) for j in range(1,len(floats[0]))]
            if not all(0 <= v <= 1 for v in p) or abs(sum(p)-1) > 2e-13:
                raise ValueError("An invalid vector occurs in the recorded chain")
            if int(row["iteration"]) != len(chains[sid])+1:
                raise ValueError("Unexpected iteration order or missing draw")
            actual = float(row["log_likelihood"])
            independent = math.fsum(n*math.log(math.fsum(v*q for v,q in zip(likes,p)))
                                    for likes,n in patterns.items())
            scaled_error = abs(independent-actual)/max(1,abs(independent))
            if not math.isfinite(scaled_error) or scaled_error > 2e-12:
                raise ValueError("The recorded log likelihood is inconsistent with the reported weights")
            max_log_error = max(max_log_error,scaled_error)
            chains[sid].append(a)
    if len(chains) != expected_chains or any(len(v) != expected_iterations for v in chains.values()):
        raise ValueError("Incomplete trace")
    # Use the final 90% of each chain for this diagnostic. Retain independent
    # non-overlapping batches within each chain; exclude only the incomplete last batch.
    retained = expected_iterations - expected_iterations//10
    chunk = math.isqrt(retained)
    blocks = [v[k:k+chunk] for v in chains.values()
              for k in range(expected_iterations//10, expected_iterations-chunk+1, chunk)]
    if chunk < 30 or len(blocks) < 40:
        raise ValueError("Too few complete batches for a stochastic comparison")
    metrics = {}
    for name, threshold, target in zip(("mean","q025_cdf","median_cdf","q975_cdf"),
                                       [None]+ref["quantiles"],[ref["mean"],0.025,0.5,0.975]):
        estimates = [statistics.fmean(x if threshold is None else x <= threshold for x in b) for b in blocks]
        estimate = statistics.fmean(estimates)
        mcse = statistics.stdev(estimates)/math.sqrt(len(estimates))
        budget = 6*mcse + 2/(chunk*len(blocks))
        metrics[name] = dict(expected=target, observed=estimate, batch_mcse=mcse, bound=budget,
                             within_bound=abs(estimate-target) <= budget)
    return dict(status="PASS" if all(v["within_bound"] for v in metrics.values()) else "PARTIAL",
                model="uniform authentic fraction and symmetric Dirichlet conditional contaminant weights",
                input_sha256=sha(count_file), trace_sha256=sha(trace_file), reads=len(rows), templates=len(like[0]),
                alpha=str(alpha), exact=ref, maximum_scaled_log_likelihood_error=max_log_error,
                trace_rows=expected_iterations*expected_chains, diagnostic_batch_size=chunk,
                diagnostic_batches=len(blocks), comparisons=metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("selftest")
    prep = commands.add_parser("prepare")
    prep.add_argument("source", type=Path)
    prep.add_argument("out", type=Path)
    check = commands.add_parser("compare")
    check.add_argument("--mn",type=Path,required=True)
    check.add_argument("--trace",type=Path,required=True)
    check.add_argument("--alpha",type=Decimal,required=True)
    check.add_argument("--chains",type=int,required=True)
    check.add_argument("--iterations",type=int,required=True)
    check.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    with localcontext() as context:
        context.prec = 64
        if args.command == "selftest":
            selftest()
        elif args.command == "prepare":
            prepare(args.source,args.out)
        else:
            report = evaluate(args.mn,args.trace,args.alpha,args.chains,args.iterations)
            create_json(args.out,report)
            print(report["status"],report["trace_rows"],"likelihoods checked")
            raise SystemExit(0 if report["status"] == "PASS" else 2)
