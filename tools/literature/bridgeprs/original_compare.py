"""Compare all scientific outputs and independently recompute each held-out validation statistic."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import statistics


def content(p):
    return gzip.open(p, "rb").read() if p.suffix == ".gz" else p.read_bytes()


def numeric(s):
    try:
        return float(s)
    except ValueError:
        return None


def validate_numeric(a, b):
    return math.isclose(a, b, rel_tol=2e-9, abs_tol=3e-13)


def compare_trees(first, second):
    # The original logs contain working directories and elapsed times.
    def files(d):
        return {p.relative_to(d).as_posix():p for p in d.rglob("*") if p.is_file() and p.suffix != ".log"}
    before, after = files(first), files(second)
    if not before or not after:
        raise ValueError(f"Missing scientific products in {first} or {second}")
    changed = []
    exact = 0
    worst_abs = 0.0
    fields_changed = 0
    passing = True
    categories = {}
    for key in sorted(before.keys() & after.keys()):
        pairs = [content(p) for p in (before[key], after[key])]
        kind = key.rsplit("/", 1)[0] if "/" in key else "final"
        counts = categories.setdefault(kind, {"files": 0, "identical": 0})
        counts["files"] += 1
        if pairs[0] == pairs[1]:
            counts["identical"] += 1
            exact += 1
            continue
        d = {"path":key, "numeric_changes":0, "different_text_or_shape":False, "max_absolute":0.0,
             "max_relative":0.0, "out_of_tolerance":0}
        try:
            left, right = (p.decode().splitlines() for p in pairs)
        except UnicodeDecodeError:
            d["different_text_or_shape"] = True
            d["payload_sha256"] = [hashlib.sha256(p).hexdigest() for p in pairs]
            changed.append(d)
            passing = False
            continue
        if len(left) != len(right):
            d["different_text_or_shape"] = True
        else:
            for l, r in zip(left, right):
                if l == r:
                    continue
                # The variance-explained summary is CSV; all other numeric products use whitespace.
                a, b = (s.split(",") if "var_explained.txt" in key else s.split() for s in (l, r))
                if len(a) != len(b):
                    d["different_text_or_shape"] = True
                    continue
                for x, y in zip(a,b):
                    if x == y:
                        continue
                    v, w = numeric(x), numeric(y)
                    if v is None or w is None or not math.isfinite(v) or not math.isfinite(w):
                        d["different_text_or_shape"] = True
                        continue
                    delta = abs(v-w)
                    d["numeric_changes"] += 1
                    d["max_absolute"] = max(d["max_absolute"], delta)
                    if delta:
                        d["max_relative"] = max(d["max_relative"], delta/max(abs(v),abs(w)))
                    d["out_of_tolerance"] += int(not validate_numeric(v,w))
        passing &= not d["different_text_or_shape"] and d["out_of_tolerance"] == 0
        fields_changed += d["numeric_changes"]
        worst_abs = max(d["max_absolute"], worst_abs)
        changed.append(d)
    return dict(status="PASS" if passing and before.keys()==after.keys() else "DIFFERENCES",
                files=len(before), packaged_files=len(after), identical_uncompressed_files=exact,
                numeric_changes=fields_changed, max_absolute_difference=worst_abs,
                comparison_relative_tolerance=2e-9, comparison_absolute_tolerance=3e-13,
                direct_only=sorted(before.keys()-after.keys()), packaged_only=sorted(after.keys()-before.keys()),
                categories=categories, differing_files=changed)


def log_likelihood(y, x, a, b):
    return math.fsum(v*(a+b*u) - (max(0,a+b*u)+math.log1p(math.exp(-abs(a+b*u)))) for v,u in zip(y,x))


def binary_r2(y, x):
    n = len(y)
    mean = statistics.mean(y)
    # Solve an unpenalized logistic intercept and slope with centered, scaled score.
    center, sd = statistics.mean(x), statistics.stdev(x)
    z = [(t-center)/sd for t in x]
    a, b = math.log(mean/(1-mean)), 0.0
    null = log_likelihood(y,z,a,b)
    for _ in range(60):
        mu = [1/(1+math.exp(-a-b*u)) for u in z]
        w = [p*(1-p) for p in mu]
        score0 = math.fsum(v-p for v,p in zip(y,mu))
        score1 = math.fsum((v-p)*u for v,p,u in zip(y,mu,z))
        w0, w1, w2 = math.fsum(w), math.fsum(v*u for v,u in zip(w,z)), math.fsum(v*u*u for v,u in zip(w,z))
        det = w0*w2-w1*w1
        da, db = (w2*score0-w1*score1)/det, (w0*score1-w1*score0)/det
        a += da
        b += db
        if max(abs(da),abs(db)) < 1e-13:
            break
    else:
        raise ArithmeticError("Independent logistic regression failed to converge")
    fitted = log_likelihood(y,z,a,b)
    return math.expm1(2*(null-fitted)/n)/math.expm1(2*null/n)


def performance(analysis, data, binary):
    pred = analysis/"AFR_weighted_combined_preds.dat"
    ve = analysis/"AFR_weighted_combined_var_explained.txt"
    with pred.open() as f:
        header = f.readline().split()
        rows = [r.split() for r in f if r.strip()]
    with ve.open() as f:
        summary = list(csv.reader(f))
    with (data/"afr_valid.dat").open() as f:
        h = f.readline().split()
        y_index = h.index("y.binary" if binary else "y")
        external = {r[h.index("IID")]:float(r[y_index]) for r in (s.split() for s in f)}
    ids = [r[0] for r in rows]
    y = [float(r[1]) for r in rows]
    if len(set(ids)) != len(ids) or set(ids)!=external.keys() or any(external[i]!=v for i,v in zip(ids,y)):
        raise ValueError("Validation participants or phenotypes differ from the authors' input")
    metrics = {}
    for j, original in enumerate(summary[1:]):
        x = [float(r[j+2]) for r in rows]
        # With the example's constant covariate the source adjusted partial R2
        # simplifies to the adjusted R2 of regression with intercept and score.
        if binary:
            independent = binary_r2(y, x)
        else:
            r_squared = statistics.correlation(y,x)**2
            independent = 1-(1-r_squared)*(len(y)-1)/(len(y)-2)
        est = float(original[2])
        if abs(est-independent) > 2e-10:
            raise ValueError(f"Independent evaluation disagrees for {original[0]}: {independent} / {est}")
        metrics[original[0]] = dict(estimate=est, independent_estimate=independent,
                                     absolute_difference=abs(est-independent), probability=float(original[1]),
                                     lower=float(original[3]), upper=float(original[4]))
    probabilities = [float(r[1]) for r in summary[1:4]]
    weighted_delta = max(abs(math.fsum(p*float(r[2+i]) for i,p in enumerate(probabilities))-float(r[5])) for r in rows)
    if weighted_delta > 1e-10:
        raise ValueError("Component probabilities did not reconstruct the original weighted predictions")
    weights_file = analysis/"AFR_weighted_combined_snp_weights.dat"
    with weights_file.open() as f:
        weights_header = f.readline().split()
        weights = [r.split() for r in f if r.strip()]
    if len(weights) != len({r[0] for r in weights}) or any(not math.isfinite(float(r[3])) for r in weights):
        raise ValueError("Incomplete or duplicate SNP weights")
    if len(metrics) != 4 or len(weights) == 0:
        raise ValueError("Incomplete model output")
    return dict(validation_samples=len(y), binary_cases=sum(y) if binary else None,
                matched_phenotype_and_id=True, score_columns=header, max_weighted_prediction_error=weighted_delta,
                performance=metrics, snp_weight_rows=len(weights), unique_weight_ids=len({r[0] for r in weights}),
                finite_snp_effects=sum(math.isfinite(float(r[3])) for r in weights), snp_weight_columns=weights_header,
                prediction_sha256=hashlib.sha256(pred.read_bytes()).hexdigest(),
                snp_weights_sha256=hashlib.sha256(weights_file.read_bytes()).hexdigest(),
                summary_sha256=hashlib.sha256(ve.read_bytes()).hexdigest())


def warning_counts(log):
    lines = log.read_text().splitlines()
    return {"missing_sex_clump_warnings":sum("Ignoring phenotypes of missing-sex samples" in line for line in lines),
            "missing_top_clump_variants":[s.split("'")[1] for s in lines if "missing from the main dataset, and is a top variant" in s],
            "r_coercion_warnings":sum("NAs introduced by coercion" in line for line in lines)}


def revision_effects(root, trait):
    primary, secondary = (root/(release+"-"+trait)/"analysis" for release in ("paper","direct"))
    pred = "AFR_weighted_combined_preds.dat"
    fields = {}
    for name in (pred, "AFR_weighted_combined_snp_weights.dat", "AFR_weighted_combined_var_explained.txt"):
        a,b = [(folder/name).read_bytes().splitlines() for folder in (primary, secondary)]
        fields[name] = {"same_data_rows":a[1:]==b[1:], "same_header":a[0]==b[0],
                        "primary_header":a[0].decode(), "november_header":b[0].decode()}
    return fields


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scratch", type=Path, required=True)
    ap.add_argument("--packaged", type=Path, help="root with paper-continuous etc from the packaged runs")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--jar", type=Path, help="required for packaged qualification")
    args = ap.parse_args()
    if args.packaged and not args.jar:
        ap.error("--packaged requires --jar")
    root = args.scratch
    results = {}
    for release, source in [("paper","publication"), ("direct","BridgePRS-e441bccdc5b831b9e32796933ade05acd3c55e99")]:
        for trait in ("continuous","binary"):
            name = release + "-" + trait
            folder = root/name
            if (folder/"exit.txt").read_text().strip() != "0":
                raise RuntimeError("Original driver failed: "+name)
            row = performance(folder/"analysis", root/source/"data", trait=="binary")
            row["original_warnings"] = warning_counts(folder/"driver.log")
            if args.packaged:
                cli_status = json.loads((args.packaged/name/"analysis-status.json").read_bytes())
                if cli_status["exit_code"] != 0 or cli_status["status"] not in {"completed", "completed-with-warnings"}:
                    raise ValueError(f"Unsuccessful package status for {name}: {cli_status}")
                row["adapter_status"] = cli_status
                row["packaged_warnings"] = warning_counts(args.packaged/name/"runtime.log")
                row["packaged"] = compare_trees(folder/"analysis", args.packaged/name/"original")
            results[name] = row
    with args.out.open("x") as f:
        passed = all(row["packaged"]["status"] == "PASS" for row in results.values()) if args.packaged else True
        receipt = dict(status="PASS" if passed else "DIFFERENCES", included_packaged=bool(args.packaged),
                       primary_release="0.1", secondary_release="2023-11-13",
                       seed=25176, cores=2, blas_threads=1, runs=results,
                       revision_final_outputs={t:revision_effects(root,t) for t in ("continuous","binary")})
        if args.jar:
            with args.jar.open("rb") as jar:
                receipt["packaged_jar_sha256"] = hashlib.file_digest(jar, "sha256").hexdigest()
        json.dump(receipt, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
