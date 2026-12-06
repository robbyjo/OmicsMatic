"""Compare anonymous published liver linewidth spectra with complete and partial workbook groups."""
from collections import defaultdict
import csv
from itertools import permutations
import math
from statistics import linear_regression, mean


def groups(path, width):
    grouped = defaultdict(list)
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            grouped[row["from"]].append(float(row[width]))
    return [sorted(values) for values in grouped.values()]


def ordered_assignment(source, printed, slope, intercept):
    # A minimum sum of squared residuals between two ordered sets has a
    # monotone solution. Each observed linewidth can support only one source edge.
    previous = [(0, 0)] * (len(printed) + 1)
    for importance in source:
        current = [(math.inf, math.inf)]
        for i, width in enumerate(printed):
            cost, maximum = previous[i]
            error = abs(importance*slope + intercept - width)
            matched = (cost + error*error, max(error, maximum))
            current.append(min(current[-1], matched))
        previous = current
    return previous[-1]


def width_control(inputs, figures):
    source = groups(inputs/"P100-fig4d/edges.tsv", "weight")
    printed = groups(figures/"P100-typeset/edges.tsv", "published_linewidth_pt")
    complete = [i for i, group in enumerate(source) if len(group)==50]
    assert len(source)==len(printed)==9 and len(complete)==2 and all(len(g)==50 for g in printed)
    calibration = source[complete[0]] + source[complete[1]]
    fits = []
    for a,b in permutations(range(9), 2):
        observed = printed[a]+printed[b]
        slope, intercept = linear_regression(calibration, observed)
        errors = [abs(slope*x+intercept-y) for x,y in zip(calibration, observed)]
        fits.append((mean(e*e for e in errors)**.5, max(errors), a, b, slope, intercept))
    fits.sort()
    rms, largest, a, b, slope, intercept = fits[0]
    remaining = [i for i in range(9) if i not in complete]
    candidates = [j for j in range(9) if j not in (a,b)]
    costs = {(i,j):ordered_assignment(source[i], printed[j], slope, intercept)
             for i in remaining for j in candidates}
    matches = sorted((sum(costs[i,j][0] for i,j in zip(remaining,perm)), perm)
                     for perm in permutations(candidates))
    count = sum(len(source[i]) for i in remaining)
    best, assignment = matches[0]
    return dict(calibration_groups=2, calibration_values=len(calibration), slopes_evaluated=len(fits),
                slope_points_per_unit=slope, intercept_points=intercept,
                calibration_rms_points=rms, next_best_calibration_rms_points=fits[1][0],
                max_calibration_error_points=largest,
                held_out_groups=len(remaining), held_out_widths=count, group_permutations=len(matches),
                held_out_best_rms_points=(best/count)**.5,
                held_out_second_best_rms_points=(matches[1][0]/count)**.5,
                max_held_out_error_points=max(costs[i,j][1] for i,j in zip(remaining,assignment)),
                scope="One-to-one width-spectrum compatibility. Gene identity and original importance values "
                      "cannot be recovered uniquely from rounded printed widths.")
