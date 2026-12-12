"""Check published P084 statistics against original statsmodels and reproducible rounding bounds.

Usage: env-0.13.2/bin/python p084_study.py WORKBOOK NEW_OUTPUT
Optional --packaged INFERENCE rechecks an existing output after Java execution.
"""
import argparse
import math
from decimal import Decimal
from collections import Counter
from pathlib import Path
import numpy as np
import statsmodels
from statsmodels.stats.contrast import ContrastResults
from study_workbook import read_sheet, read_table, write_json, write_table


def rounding_bounds(value):
    """Interval for a reported nonnegative magnitude, including precision boundaries."""
    if value == 0:
        return 0.0, 0.0
    dec = Decimal(str(value))

    def unit(v):
        exponent = v.adjusted()
        if v < Decimal("0.0001"):
            return Decimal(10) ** (exponent - 2)
        return Decimal(10) ** max(-9, exponent - 9)

    # The workbook switches to scientific notation below 0.0001.
    # The exact displayed boundary can be approached from either format.
    return float(dec - unit(dec.next_minus()) / 2), float(dec + unit(dec) / 2)


def infer(statistic, distribution, df):
    if distribution == "t":
        return float(ContrastResults(t=statistic, df_denom=df).pvalue)
    return float(ContrastResults(statistic=np.array(statistic), distribution="norm").pvalue)


def verify(workbook, output):
    if statsmodels.__version__ != "0.13.2":
        raise RuntimeError("The published implementation was statsmodels 0.13.2.")
    data = read_sheet(workbook, "S5_blood_readout-clinical_assoc")
    header = data[5]
    terms = [(header[c][2:], c, next(k for k,v in header.items() if v=="t_"+header[c][2:]),
              next(k for k,v in header.items() if v=="beta_"+header[c][2:]))
             for c in "GHIJKLMNO"]
    rows, comparisons = [], []
    counts, traits, readouts = Counter(), {}, set()
    failed_models, failed_terms, maxima = {}, {}, {}
    for idx, source in data.items():
        if idx < 6:
            continue
        kind = source["B"]
        if kind not in ("lab","disease"):
            raise ValueError(kind)
        counts[kind] += 1
        traits.setdefault(kind,set()).add(source["A"])
        readouts.add(source["C"])
        distribution = "t" if kind == "lab" else "normal"
        df = int(source["F"]) - len(terms) if distribution=="t" else None
        model = f"P084-R{idx}"
        for term, p_col, stat_col, beta_col in terms:
            p, statistic, beta = (float(source[k]) for k in (p_col, stat_col, beta_col))
            if not all(math.isfinite(v) for v in (p,statistic,beta)) or not 0<=p<=1:
                raise ValueError((model,term))
            prob = infer(statistic,distribution,df)
            stat_low, stat_high = rounding_bounds(abs(statistic))
            p_low, p_high = rounding_bounds(p)
            minp = infer(stat_high, distribution,df)
            maxp = infer(stat_low, distribution,df)
            # A few ulps guard the bounds only at the arithmetic endpoints.
            eps = 8*math.ulp(max(p,prob))
            inside = minp <= p_high+eps and p_low <= maxp+eps
            if not inside:
                failed_models.setdefault(kind,set()).add(model)
                failed_terms.setdefault(kind,Counter())[term] += 1
            difference = abs(p-prob)
            maxima[kind] = max(difference,maxima.get(kind,0))
            rows.append(dict(model=model,term=term,statistic=statistic,distribution=distribution,
                             df_resid="" if df is None else df,estimate=beta))
            comparisons.append(dict(model=model,term=term,reported_p=p,original_p=prob,
                                    abs_difference=difference,probability_at_statistic_rounding_low=minp,
                                    probability_at_statistic_rounding_high=maxp,
                                    reported_p_rounding_low=p_low,reported_p_rounding_high=p_high,within_rounding=int(inside)))
    result = {"statsmodels":statsmodels.__version__,"input":len(rows),"models":dict(counts),
              "distinct_clinical_traits":{k:len(v) for k,v in traits.items()},
              "distinct_blood_readouts":len(readouts),"terms_per_model":len(terms),
              "source_columns":[header[c] for c in header],"max_abs_difference":maxima,
              "assumption":"The authors’ notebooks export results.nobs as n total. Lab df_resid = n total minus nine under the full-rank assumption.",
              "failed_terms_by_name":{k:dict(v) for k,v in failed_terms.items()},
              "failed_model_counts":{k:len(v) for k,v in failed_models.items()}}
    write_table(output/"summaries.tsv", rows[0].keys(), rows)
    write_table(output/"original.tsv", comparisons[0].keys(), comparisons)
    write_json(output/"reference-summary.json",result)


def package_check(output, packed):
    key = lambda row:(row["model"],row["term"])
    original = {key(r):float(r["original_p"]) for r in read_table(output/"original.tsv")}
    actual = {key(r):float(r["pvalue"]) for r in read_table(packed)}
    if actual.keys() != original.keys():
        raise ValueError("Packaged and original term/model identifiers differ")
    max_absolute = max(abs(actual[k]-v) for k,v in original.items())
    max_relative = max(abs(actual[k]-v)/v for k,v in original.items() if v>=1e-300)
    result = {"models_and_terms":len(actual),"max_abs_p":max_absolute,
              "max_relative_p_above_1e-300":max_relative}
    write_json(output/"package-summary.json",result)
    if max_absolute > 1e-10 or max_relative > 1e-8:
        raise ArithmeticError(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--packaged",type=Path)
    args = parser.parse_args()
    if args.packaged:
        package_check(args.output,args.packaged)
    else:
        args.output.mkdir(mode=0o700)
        verify(args.workbook,args.output)
