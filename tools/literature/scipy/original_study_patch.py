"""Re-evaluate the deposited-cluster study pairs with a second genuine SciPy release."""
import argparse
import csv
import gzip
import hashlib
import json
import struct
import warnings
from collections import Counter
from pathlib import Path

import numpy as np
import scipy
from scipy import stats


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda:stream.read(1048576), b""):
            h.update(part)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--original", required=True, type=Path)
    parser.add_argument("--pairs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if scipy.__version__ != "1.10.0":
        parser.error("This sensitivity check requires the original SciPy 1.10.0.")
    opener = gzip.open if args.matrix.suffix == ".gz" else open
    with opener(args.matrix, "rt", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        if header[0] != "sample" or len(header) != len(set(header)):
            raise ValueError("Expected sample followed by unique feature identifiers.")
        matrix = np.array([row[1:] for row in reader], dtype=float)
    feature_index = {name:i for i, name in enumerate(header[1:])}
    with args.pairs.open(newline="") as stream:
        pairs = [(row["feature_a"],row["feature_b"]) for row in csv.DictReader(stream, delimiter="\t")]
    with args.original.open(newline="") as stream:
        source = list(csv.DictReader(stream, delimiter="\t"))
    if pairs != [(row["feature_a"],row["feature_b"]) for row in source]:
        raise ValueError("The ordered study pair list and original output differ.")
    estimates, reference_values = hashlib.sha256(), hashlib.sha256()
    max_r = max_p = 0.
    exact_r = exact_p = 0
    recorded_warnings = Counter()
    for pair, row in zip(pairs, source):
        a, b = (matrix[:,feature_index[name]] for name in pair)
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            r,p = stats.spearmanr(a,b)
        recorded_warnings.update(w.category.__name__ for w in seen)
        rr, pp = float(row["rho"]), float(row["pvalue"])
        if not all(np.isfinite(v) for v in (r,p,rr,pp)):
            raise ValueError("Unexpected nonfinite result in a deposited-cluster pair.")
        exact_r += int(r == rr)
        exact_p += int(p == pp)
        max_r = max(max_r,abs(r-rr))
        max_p = max(max_p,abs(p-pp))
        estimates.update(struct.pack("<dd",r,p))
        reference_values.update(struct.pack("<dd",rr,pp))
    result = {"status":"passed" if max(max_r,max_p)<=1e-14 else "differences",
              "study":"P234 whole blood", "evaluated_scipy":scipy.__version__,
              "source_reference_scipy":"1.10.1", "numpy":np.__version__,
              "samples":matrix.shape[0], "features":matrix.shape[1], "pairs":len(pairs),
              "chromosomes":len({s["chromosome"] for s in source}),
              "clusters":len({s["cluster"] for s in source}), "statistic_exact":exact_r,
              "pvalue_exact":exact_p, "maximum_absolute_statistic_difference":max_r,
              "maximum_absolute_pvalue_difference":max_p,
              "source_ordered_doubles_sha256":reference_values.hexdigest(),
              "evaluated_ordered_doubles_sha256":estimates.hexdigest(),
              "warning_counts":dict(recorded_warnings),
              "inputs_sha256":{p.name:digest(p) for p in [args.matrix,args.original,args.pairs]},
              "script_sha256":digest(Path(__file__))}
    with args.out.open("x") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    if result["status"]!="passed":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
