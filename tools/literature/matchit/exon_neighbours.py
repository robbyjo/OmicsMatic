"""Independently check the public MosCoverY exon match against its stated design.

Fits a binomial model using a Newton solve of the likelihood score. For each
reported slot, searches every still-available control within the covariate
calipers. Equal-distance choices are counted separately. No R package is used.
"""
import argparse
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.special import expit


def table(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source, delimiter="\t"))


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def logistic(covariates, treatment):
    center = covariates.mean(axis=0)
    scale = covariates.std(axis=0)
    design = np.column_stack((np.ones(treatment.size), (covariates-center)/scale))
    prevalence = treatment.mean()
    coef = np.array([math.log(prevalence/(1-prevalence)), 0., 0.])
    for iteration in range(1, 51):
        probability = expit(design @ coef)
        score = design.T @ (treatment-probability)
        weights = probability*(1-probability)
        information = design.T @ (weights[:, None]*design)
        step = np.linalg.solve(information, score)
        coef += step
        if np.max(np.abs(step)) <= 1e-12:
            break
    else:
        raise ArithmeticError("Logistic fit did not converge")
    probability = expit(design @ coef)
    original_scale = coef[1:]/scale
    beta = [coef[0]-center.dot(original_scale), *original_scale]
    return probability, dict(iterations=iteration, coefficients=dict(zip(("intercept","GC","length"), beta)),
                             maximum_absolute_score=float(np.abs(design.T@(treatment-probability)).max()))


def iteratively_reweighted_fit(x, y):
    """Recompute the binomial GLM at the default relative deviance stopping rule."""
    design = np.column_stack((np.ones(len(y)), (x-x.mean(axis=0))/x.std(axis=0)))
    mu = (y+0.5)/2.
    eta = np.log(mu/(1.-mu))
    def deviance(linear):
        return 2*np.sum(np.logaddexp(0.,linear)-y*linear)
    previous = deviance(eta)
    for iteration in range(1,26):
        w = mu*(1.-mu)
        working_response = eta+(y-mu)/w
        coef = np.linalg.solve(design.T@(design*w[:,None]), design.T@(w*working_response))
        eta = design@coef
        mu = expit(eta)
        current = deviance(eta)
        relative = abs(current-previous)/(0.1+abs(current))
        if relative < 1e-8:
            return mu, dict(iterations=iteration, relative_deviance_change=relative, deviance=current)
        previous = current
    raise ArithmeticError("Binomial IRLS reached 25 iterations")


def balance(x, treated, discarded, weights):
    result = {}
    for j, name in enumerate(("GC","length")):
        values = x[:,j]
        sd = values[treated].std(ddof=1)
        stages = {}
        for stage, analysis_weight in (("eligible_before_matching", np.ones(len(x))),
                                       ("within_common_support", (~discarded).astype(float)),
                                       ("matched", weights)):
            mt = np.average(values[treated], weights=analysis_weight[treated])
            mc = np.average(values[~treated], weights=analysis_weight[~treated])
            stages[stage] = dict(treated_mean=mt,control_mean=mc,mean_difference=mt-mc,
                                 standardized_mean_difference=(mt-mc)/sd)
        result[name] = dict(unmatched_treated_sd=sd, stages=stages)
    return result


def audit(data, unit_file, pair_file):
    exons = table(data)
    ids = {row["id"]: i for i,row in enumerate(exons)}
    assert len(ids) == len(exons)
    x = np.array([[float(r["GC"]),float(r["length"])] for r in exons])
    treated = np.array([r["chrY"] == "1" for r in exons])
    assert all(r["chrY"] in {"0","1"} and int(r["end"])-int(r["start"]) == int(float(r["length"]))
               for r in exons)
    optimum, fit = logistic(x,treated.astype(float))
    scores, irls = iteratively_reweighted_fit(x,treated.astype(float))
    y_scores = scores[treated]
    discarded = (~treated) & ((scores < y_scores.min()) | (scores > y_scores.max()))
    widths = np.array([.01,5.])*x[~discarded].std(axis=0,ddof=1)
    units = table(unit_file)
    assert len(units)==len(ids) and {row["id"] for row in units} == set(ids)
    units = sorted(units,key=lambda r: ids[r["id"]])
    reported_scores = np.array([float(r["distance"]) for r in units])
    reported_weights = np.array([float(r["weights"]) for r in units])
    assert all(r["treatment"] == str(int(treated[i])) and r["discarded"].lower() in {"true","false","0","1"}
               for i,r in enumerate(units))
    reported_discard = np.array([r["discarded"].lower() in {"true","1"} for r in units])
    score_error = abs(scores-reported_scores)
    if score_error.max() > 1e-11 or not np.array_equal(discarded,reported_discard):
        raise ValueError("Propensity or common-support decisions disagree: {}".format(
            (score_error.max(),np.count_nonzero(discarded!=reported_discard))))
    observed, reused, counts = {}, set(), Counter()
    for row in table(pair_file):
        t,c,j = ids[row["treated_id"]],ids[row["control_id"]],int(row["round"])
        if ((j,t) in observed or c in reused or not treated[t] or treated[c]
                or not 1 <= j <= 100 or discarded[c]):
            raise ValueError("Invalid slot or reused control: "+str(row))
        if not (row["subclass"]==units[t]["subclass"]==units[c]["subclass"]):
            raise ValueError("Subclass membership disagrees: "+str(row))
        observed[j,t]=c
        reused.add(c)
        counts[t]+=1

    # Enumerate eligible controls separately for each Y exon. Sorting or tie-breaking
    # in the implementation under test never enters the independent distance search.
    controls = np.where((~treated) & (~discarded))[0]
    targets = sorted(np.where(treated)[0],key=lambda i: -scores[i])
    eligible = {t:controls[np.all(np.abs(x[controls]-x[t]) <= widths,axis=1)] for t in targets}
    available = np.ones(len(x),dtype=bool)
    tied = 0
    unmatched = 0
    max_excess = 0.
    max_gap = np.zeros(2)
    pair_distances = []
    for j in range(1,101):
        for t in targets:
            pool = eligible[t]
            pool = pool[available[pool]]
            c = observed.get((j,t))
            if c is None:
                if pool.size:
                    raise ValueError("Unfilled slot with admissible controls: "+str((j,exons[t]["id"],len(pool))))
                unmatched += 1
                continue
            if c not in pool:
                raise ValueError("Selected control violates a caliper: "+str((j,exons[t]["id"],exons[c]["id"])))
            distances = np.abs(scores[pool]-scores[t])
            minimum = distances.min()
            actual = abs(scores[c]-scores[t])
            # One part in 10^12 of the probability scale accounts for GLM roundoff.
            tol = 1e-12
            excess = actual-minimum
            if excess > tol:
                raise ValueError("Closer admissible control exists: "+str((j,exons[t]["id"],exons[c]["id"],excess)))
            tied += int(np.count_nonzero(np.abs(distances-minimum)<=tol)>1)
            max_excess = max(max_excess,excess)
            max_gap = np.maximum(max_gap,np.abs(x[c]-x[t]))
            pair_distances.append(actual)
            available[c]=False

    # ATT control weights are proportional to the reciprocal of the number
    # of controls in their subclass, normalized to mean one among used controls.
    expected = np.zeros(len(x))
    normalizer = len(reused)/len(counts)
    for (_,t),c in observed.items():
        expected[t] = 1.
        expected[c] = normalizer/counts[t]
    weight_error = np.abs(expected-reported_weights).max()
    if weight_error > 1e-10:
        raise ValueError("Matching weights differ: "+str(weight_error))
    return dict(inputs={p.name:sha(p) for p in (data,unit_file,pair_file)},
                exons=len(exons), y_exons=int(sum(treated)), autosomal_exons=int(sum(~treated)),
                model=fit, finite_irls=irls, score_max_absolute_difference=score_error.max(),
                maximum_likelihood_vs_reported_max_difference=np.abs(optimum-reported_scores).max(),
                discarded_controls=int(sum(discarded)), matched_y_exons=len(counts),
                assigned_controls=len(reused), rounds=100, unfilled_slots=unmatched,
                matched_slots_with_distance_ties=tied, maximum_excess_over_nearest_probability_gap=max_excess,
                median_absolute_probability_gap=float(np.median(pair_distances)),
                maximum_weight_difference=float(weight_error),
                controls_per_matched_y={str(n):int(k) for n,k in sorted(Counter(counts.values()).items())},
                caliper_width=dict(zip(("GC","length"),widths)),
                maximum_observed_pair_difference=dict(zip(("GC","length"),max_gap)),
                balance=balance(x,treated,discarded,expected))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("data","units","pairs","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--source",required=True,choices=("authors","native","original"))
    args = parser.parse_args()
    r = audit(args.data,args.units,args.pairs)
    r.update(status="PASS",comparison=args.source,validator_sha256=sha(Path(__file__)))
    with args.out.open("x") as out:
        json.dump(r,out,indent=2,allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
