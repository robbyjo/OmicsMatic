"""Run two-dimensional Euclidean t-SNE with the requested original scikit-learn release."""
import argparse
import csv
import gzip
import json
import math
import os
from pathlib import Path
import sys
import warnings

# Set these before importing any binary numerical package. The fit also limits loaded pools.
for variable in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"]:
    os.environ[variable] = "1"

VERSIONS = {"1.1.3","1.3.2","1.7.1"}


def read_matrix(path, np):
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows, [])
        if len(header)<2 or header[0]!="sample" or any(not name.strip() for name in header) or len(set(header[1:]))!=len(header)-1:
            raise ValueError("Use sample followed by distinct, nonblank feature names")
        labels, seen, matrix = [], set(), []
        for line, fields in enumerate(rows,2):
            if len(fields)!=len(header) or not fields[0].strip() or fields[0] in seen:
                raise ValueError(f"Check the row width and the unique sample identifier at line {line}")
            try:
                values = [float(cell) for cell in fields[1:]]
            except ValueError:
                raise ValueError(f"Supply numeric features at line {line}") from None
            if not all(math.isfinite(x) for x in values):
                raise ValueError(f"Supply finite features at line {line}")
            labels.append(fields[0])
            seen.add(fields[0])
            matrix.append(values)
    if len(matrix)<2:
        raise ValueError("t-SNE requires at least two sample rows")
    return labels, header[1:], np.asarray(matrix,dtype=np.float64)


def fit(args, np, sklearn, scipy, TSNE, StandardScaler, threadpool_limits):
    labels, features, x = read_matrix(args.matrix, np)
    n,p = x.shape
    if not 0 < args.perplexity < n:
        raise ValueError(f"Set perplexity strictly between zero and the sample count ({n})")
    if args.iterations < 250 or not math.isfinite(args.early_exaggeration) or args.early_exaggeration < 1:
        raise ValueError("Use at least 250 iterations and finite early exaggeration >= 1")
    if not 0 <= args.angle <= 1 or not 0 <= args.seed <= 2**32-1:
        raise ValueError("Use an angle in [0,1] and a seed in [0,4294967295]")
    params = dict(n_components=2, perplexity=args.perplexity, method=args.method, angle=args.angle,
                  early_exaggeration=args.early_exaggeration, metric="euclidean", n_jobs=1,
                  random_state=args.seed, verbose=args.verbose)
    parameter = "max_iter" if args.version == "1.7.1" else "n_iter"
    params[parameter] = args.iterations
    if args.init != "default":
        params["init"] = args.init
    if args.learning_rate != "default":
        if args.learning_rate == "auto":
            params["learning_rate"] = "auto"
        else:
            rate = float(args.learning_rate)
            if not math.isfinite(rate) or rate<=0:
                raise ValueError("Supply a finite positive learning rate, auto or default")
            params["learning_rate"] = rate
    model = TSNE(**params)
    expected_init = model.init if model.init != "warn" else "random"
    if expected_init == "pca" and p < 2:
        raise ValueError("PCA initialization needs at least two features. Supply more features or choose random initialization")
    notes = []
    with warnings.catch_warnings(record=True) as captured, threadpool_limits(limits=1):
        warnings.simplefilter("always")
        constant = np.all(x == x[0,:],axis=0)
        if np.any(constant):
            notes.append(f"Constant features: {int(np.sum(constant))} of {p}. Check that the input features carry the intended variation.")
        if expected_init == "pca" and np.all(constant):
            raise ValueError("PCA initialization has no varying feature. Supply data with variation or choose random initialization")
        if args.standardize == "zscore":
            x = StandardScaler().fit_transform(x)
        result = model.fit_transform(x)
        for warning in captured:
            text = f"{warning.category.__name__}: {warning.message}"
            if text not in notes:
                notes.append(text)
    kl = float(model.kl_divergence_)
    idx = int(model.n_iter_)
    rate = float(model._learning_rate if args.version=="1.1.3" else model.learning_rate_)
    effective_init = model._init if args.version=="1.1.3" else model.init
    if not np.all(np.isfinite(result)):
        notes.append("The original fit returned nonfinite coordinates. Inspect the input scale and initialization before interpreting the embedding.")
    if not math.isfinite(kl) or kl==np.finfo(np.float64).max:
        notes.append("The original fit did not return a finite, evaluated post-exaggeration KL loss. Increase the iteration limit beyond 250 and inspect the input.")
    elif args.iterations==250:
        notes.append("The requested fit ends at the early-exaggeration boundary. Increase the iteration limit to evaluate post-exaggeration convergence.")
    with open("embedding.tsv","w",encoding="utf8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["sample","TSNE1","TSNE2"])
        for label, xy in zip(labels,result):
            writer.writerow([label,float(xy[0]),float(xy[1])])
    with open("fit.tsv","w",encoding="utf8",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["n_samples","n_features","kl_divergence","n_iter","learning_rate"])
        writer.writerow([n,p,kl,idx,rate])
    runtime = dict(sklearn=sklearn.__version__, numpy=np.__version__, scipy=scipy.__version__,
                   python=sys.version.split()[0], samples=n, features=p, input_dtype=str(x.dtype),
                   embedding_dtype=str(result.dtype), n_components=2, metric="euclidean", n_jobs=1,
                   numerical_threads=1, method=args.method, angle=args.angle, perplexity=args.perplexity,
                   max_iterations=args.iterations, original_iteration_parameter=parameter, n_iter=idx,
                   standardization=args.standardize, seed=args.seed, verbose=args.verbose,
                   early_exaggeration=args.early_exaggeration, learning_rate_option=args.learning_rate,
                   effective_learning_rate=rate, init_option=args.init, effective_init=effective_init)
    Path("runtime.json").write_text(json.dumps(runtime,indent=2)+"\n",encoding="utf8")
    Path("warnings.txt").write_text("".join(note+"\n" for note in notes),encoding="utf8")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("matrix",type=Path)
    parser.add_argument("version",choices=sorted(VERSIONS))
    parser.add_argument("--method",choices=["exact","barnes_hut"],required=True)
    parser.add_argument("--perplexity",type=float,required=True)
    parser.add_argument("--iterations",type=int,required=True)
    parser.add_argument("--seed",type=int,required=True)
    parser.add_argument("--init",choices=["default","pca","random"],required=True)
    parser.add_argument("--learning-rate",required=True)
    parser.add_argument("--early-exaggeration",type=float,required=True)
    parser.add_argument("--angle",type=float,required=True)
    parser.add_argument("--standardize",choices=["none","zscore"],required=True)
    parser.add_argument("--verbose",type=int,choices=[0,1,2],required=True)
    args=parser.parse_args()
    try:
        import sklearn
        if sklearn.__version__ != args.version:
            raise ImportError(f"Requested scikit-learn {args.version}, found {sklearn.__version__}")
        import numpy as np
        import scipy
        from sklearn.manifold import TSNE
        from sklearn.preprocessing import StandardScaler
        from threadpoolctl import threadpool_limits
    except (ImportError,OSError,ValueError) as exc:
        Path("problem.txt").write_text(f"{exc}. Supply an interpreter with scikit-learn=={args.version} and compatible numerical dependencies.",encoding="utf8")
        return 3
    try:
        fit(args,np,sklearn,scipy,TSNE,StandardScaler,threadpool_limits)
    except FileNotFoundError as exc:
        Path("problem.txt").write_text(f"{exc}. Restore the required matrix.",encoding="utf8")
        return 3
    except (RuntimeError, ValueError, OSError, csv.Error, ArithmeticError) as exc:
        Path("problem.txt").write_text(f"{exc}. Inspect matrix dimensions, feature scaling and t-SNE parameters.",encoding="utf8")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
