"""Fit explicitly specified regression models with the selected original statsmodels release."""
import argparse
import csv
from decimal import Decimal, InvalidOperation
import gzip
import json
import math
from pathlib import Path
import sys
import warnings


def stop(message, code):
    Path("problem.txt").write_text(message, encoding="utf-8")
    return code


def numeric(field, name, line):
    try:
        value = float(field)
    except ValueError:
        raise ValueError(f"Line {line}: {name} must be numeric") from None
    if not math.isfinite(value):
        raise ValueError(f"Line {line}: {name} is nonfinite. Supply complete finite model inputs")
    return value


def frequency(field, name, line):
    value = numeric(field, name, line)
    try:
        exact = Decimal(field)
    except InvalidOperation:
        raise ValueError(f"Line {line}: {name} must be a positive integer frequency") from None
    if value <= 0 or not value.is_integer() or exact != int(value):
        raise ValueError(f"Line {line}: {name} must be a positive integer frequency representable in float64")
    return value


def design_input(args, predictors):
    opener = gzip.open if args.input.name.endswith(".gz") else open
    groups = {}
    with opener(args.input, "rt", encoding="utf-8", newline="") as source:
        reader = csv.reader(source, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = next(reader, [])
        if not names or len(set(names)) != len(names) or any(not name.strip() for name in names):
            raise ValueError("Supply a tab-separated header with distinct nonempty column names")
        index = {name: i for i,name in enumerate(names)}
        required = [args.response, *predictors, args.by, args.group, args.freq_weights]
        for name in required:
            if name is not None and name not in index:
                raise ValueError(f"Missing input column {name}")
        for line, row in enumerate(reader, 2):
            if len(row) != len(names):
                raise ValueError(f"Line {line}: expected {len(names)} tab-separated fields")
            label = row[index[args.by]] if args.by else "all"
            cluster = row[index[args.group]] if args.group else None
            if not label.strip() or (cluster is not None and not cluster.strip()):
                raise ValueError(f"Line {line}: empty model or cluster identifier")
            y = numeric(row[index[args.response]], args.response, line)
            if (args.method in ("binomial","logit") or args.family == "binomial") and y not in (0,1):
                raise ValueError(f"Line {line}: use binary 0 or 1 in {args.response}")
            if args.family == "poisson" and y < 0:
                raise ValueError(f"Line {line}: Poisson responses must be nonnegative")
            x = ([1.0] if args.intercept == "true" else []) + [numeric(row[index[name]], name, line) for name in predictors]
            freq = frequency(row[index[args.freq_weights]], args.freq_weights, line) if args.freq_weights else None
            groups.setdefault(label, []).append((y, x, freq, cluster))
    if not groups:
        raise ValueError("The model input has zero observations")
    return groups


def fit_group(np, sm, method, rows, args):
    y = np.array([r[0] for r in rows])
    x = np.array([r[1] for r in rows])
    if method == "ols":
        fit = sm.OLS(y,x).fit(method="pinv")
    elif method == "binomial":
        freq = np.array([r[2] for r in rows]) if args.freq_weights else None
        fit = sm.GLM(y,x,family=sm.families.Binomial(),freq_weights=freq).fit()
    elif method == "logit":
        fit = sm.Logit(y,x).fit(method="newton",disp=False)
    else:
        families = {"gaussian": sm.families.Gaussian, "poisson": sm.families.Poisson, "binomial": sm.families.Binomial}
        corr = sm.cov_struct.Exchangeable() if args.correlation == "exchangeable" else sm.cov_struct.Independence()
        fit = sm.GEE(y,x,groups=np.array([r[3] for r in rows]),family=families[args.family](),cov_struct=corr).fit(cov_type="robust")
    return fit,x


def run(args):
    try:
        import statsmodels
        if statsmodels.__version__ != args.version:
            return stop(f"Requested statsmodels=={args.version}, found {statsmodels.__version__}. Supply the matching interpreter",3)
        import numpy as np
        import scipy
        import pandas
        import statsmodels.api as sm
    except (ImportError, OSError, ValueError) as err:
        return stop(f"Cannot import statsmodels=={args.version} and its numerical dependencies. Check the selected interpreter: {err}",3)
    predictors = args.predictors.split(",") if args.predictors else []
    terms = (["const"] if args.intercept == "true" else []) + predictors
    if not terms or len(set(terms)) != len(terms) or any(not t.strip() for t in terms):
        return stop("Supply distinct nonempty predictor terms. The automatic intercept uses the name const",2)
    if args.method == "gee":
        if not args.group:
            return stop("GEE requires --group with the observation cluster identifier",2)
        args.family = args.family or "gaussian"
        args.correlation = args.correlation or "independence"
    elif any(v is not None for v in (args.group,args.family,args.correlation)):
        return stop("The group, family and correlation options apply to GEE",2)
    if args.freq_weights and args.method != "binomial":
        return stop("Frequency weights are supported for the binomial GLM",2)
    groups = design_input(args,predictors)
    with open("coefficients.tsv","w",encoding="utf-8",newline="") as co, open(
            "fit.tsv","w",encoding="utf-8",newline="") as fo, open("warnings.txt","w",encoding="utf-8") as notes:
        coeff = csv.writer(co,delimiter="\t",lineterminator="\n")
        summary = csv.writer(fo,delimiter="\t",lineterminator="\n")
        coeff.writerow(["model","term","estimate","std_error","statistic","pvalue","ci_low","ci_high"])
        summary.writerow(["model","nobs","rank","df_model","df_resid","scale","ssr","r_squared","converged"])
        for label, rows in groups.items():
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                try:
                    fit, x = fit_group(np,sm,args.method,rows,args)
                    rank = int(fit.model.rank) if args.method == "ols" else int(np.linalg.matrix_rank(x))
                    intervals = np.asarray(fit.conf_int(alpha=.05))
                    params = np.column_stack((fit.params, fit.bse, fit.tvalues, fit.pvalues, intervals))
                    for term, values in zip(terms,params):
                        coeff.writerow([label,term,*values])
                    conv = None if args.method == "ols" else (fit.mle_retvals["converged"] if args.method == "logit" else fit.converged)
                    summary.writerow([label,int(fit.nobs),rank,fit.df_model,fit.df_resid,fit.scale,
                                      fit.ssr if args.method == "ols" else "",fit.rsquared if args.method == "ols" else "",
                                      "" if conv is None else str(bool(conv)).lower()])
                except Exception as err:
                    detail = "; ".join(dict.fromkeys(str(w.message) for w in caught))
                    return stop(f"Model {label}: statsmodels {args.version} {args.method} failed ({type(err).__name__}: {err}). "
                                f"Check outcome variation, separation, grouping and design rank." + (f" Upstream warning: {detail}" if detail else ""),2)
            for message in dict.fromkeys(f"{w.category.__name__}: {w.message}" for w in caught):
                print(f"Model {label}: {message}",file=notes)
            if rank < x.shape[1]:
                print(f"Model {label}: rank-deficient design ({rank} of {x.shape[1]} terms). Check collinear predictors.",file=notes)
            if conv is not None and not conv:
                print(f"Model {label}: the original solver did not converge. Inspect separation, scaling and model specification.",file=notes)
            if not np.isfinite(params).all():
                print(f"Model {label}: original coefficient or inferential fields are nonfinite. Check residual degrees of freedom and estimability.",file=notes)
    runtime = dict(statsmodels=statsmodels.__version__, numpy=np.__version__, scipy=scipy.__version__,
                   pandas=pandas.__version__, python=sys.version.split()[0], method=args.method,
                   family=args.family, working_correlation=args.correlation, series=len(groups))
    Path("runtime.json").write_text(json.dumps(runtime,indent=2)+"\n", encoding="utf-8")
    return 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("version")
    parser.add_argument("--method",choices=("ols","binomial","logit","gee"),required=True)
    parser.add_argument("--response",required=True)
    parser.add_argument("--predictors")
    parser.add_argument("--by")
    parser.add_argument("--intercept",choices=("true","false"),default="true")
    parser.add_argument("--freq-weights")
    parser.add_argument("--group")
    parser.add_argument("--family",choices=("gaussian","poisson","binomial"))
    parser.add_argument("--correlation",choices=("independence","exchangeable"))
    try:
        return run(parser.parse_args())
    except (ValueError, OSError, UnicodeError, csv.Error) as err:
        return stop(str(err),2)


if __name__ == "__main__":
    sys.exit(main())
