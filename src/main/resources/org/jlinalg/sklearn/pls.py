"""Execute the exact installed scikit-learn PLSRegression release on CLI-aligned dense tables."""
import csv
import json
import os
from pathlib import Path
import sys
import warnings

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[variable] = "1"


def read(path, np):
    with open(path, encoding="utf8", newline="") as source:
        rows = csv.reader(source, delimiter="\t")
        header = next(rows)
        labels, values = [], []
        for row in rows:
            labels.append(row[0])
            values.append([float(v) for v in row[1:]])
    return labels, header[1:], np.asarray(values, dtype=np.float64)


def table(file, first, ids, columns, values):
    with open(file, "w", encoding="utf8", newline="") as sink:
        writer = csv.writer(sink, delimiter="\t", lineterminator="\n")
        writer.writerow([first, *columns])
        for label, row in zip(ids, values):
            writer.writerow([label, *row])


def execute(args):
    x_path, y_path, new_path, version, components, scale, limit, tolerance = args
    try:
        import sklearn
        if sklearn.__version__ != version:
            raise ImportError(f"Requested scikit-learn {version}, found {sklearn.__version__}")
        import numpy as np
        import scipy
        from sklearn.cross_decomposition import PLSRegression
        from threadpoolctl import threadpool_limits
    except (ImportError, OSError, ValueError) as exc:
        Path("problem.txt").write_text(f"{exc}. Supply --python pointing to scikit-learn=={version} with compatible dependencies.", encoding="utf8")
        return 3

    samples, predictors, x = read(x_path, np)
    y_ids, targets, y = read(y_path, np)
    new_ids, new_columns, pred_x = read(new_path, np)
    if samples != y_ids or predictors != new_columns:
        raise ValueError("Canonical sample or feature labels do not match")
    components = int(components)
    model = PLSRegression(n_components=components, scale=scale=="true",
                          max_iter=int(limit), tol=float(tolerance))
    with warnings.catch_warnings(record=True) as caught, threadpool_limits(limits=1):
        warnings.simplefilter("always")
        model.fit(x,y)
        pred = np.asarray(model.predict(pred_x)).reshape(len(new_ids),len(targets))
        test_t = model.transform(pred_x)
        # Response variance explained by component h is ||t_h||² ||q_h||².
        ss = np.sum(model.x_scores_ ** 2,axis=0) * np.sum(model.y_loadings_ ** 2,axis=0)
        norm_squared = np.sum(model.x_weights_ ** 2,axis=0)
        fractions = np.divide(model.x_weights_ ** 2, norm_squared,
                              out=np.zeros_like(model.x_weights_), where=norm_squared>0)
        notes = list(dict.fromkeys(f"{w.category.__name__}: {w.message}" for w in caught))
        if any(w.category.__name__ == "ConvergenceWarning" for w in caught):
            notes.append("Check the affected fit and increase --max-iterations if convergence is required.")
        if len(model.n_iter_) < components:
            notes.append("Fewer components were extracted than requested. Inspect response variation before interpreting trailing components.")
        if np.sum(ss)>0:
            vip = np.sqrt(len(predictors)*(fractions @ ss)/np.sum(ss))
        else:
            vip = np.full(len(predictors),np.nan)
            notes.append("VIP is undefined because the fitted components explain no response variation. Check the responses.")
    axes = [f"PLS{i+1}" for i in range(components)]
    for side, ids, tag in (("x",predictors,"feature"),("y",targets,"response")):
        scores = getattr(model,side+"_scores_")
        table(side+"-scores.tsv","sample",samples,axes,scores)
        for field in ("weights","loadings","rotations"):
            table(f"{side}-{field}.tsv",tag,ids,axes,getattr(model,side+"_"+field+"_"))
        table(side+"-scaling.tsv",tag,ids,["mean","scale"],
              zip(getattr(model,"_"+side+"_mean"),getattr(model,"_"+side+"_std")))
    table("coefficients.tsv","response",targets,predictors,model.coef_)
    table("vip.tsv","feature",predictors,["VIP"],vip[:,None])
    table("iterations.tsv","component",axes[:len(model.n_iter_)],["iterations"],[[i] for i in model.n_iter_])
    table("predictions.tsv","sample",new_ids,targets,pred)
    table("prediction-scores.tsv","sample",new_ids,axes,test_t)
    proof = dict(python=sys.version.split()[0],scikit_learn=sklearn.__version__,numpy=np.__version__,
                 scipy=scipy.__version__,components=components,extracted_components=len(model.n_iter_),
                 algorithm="nipals",mode="A",deflation="regression",scale=model.scale,
                 max_iterations=model.max_iter,tolerance=model.tol,numerical_threads=1)
    Path("runtime.json").write_text(json.dumps(proof,indent=2)+"\n",encoding="utf8")
    Path("warnings.txt").write_text("".join(n+"\n" for n in notes), encoding="utf8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(execute(sys.argv[1:]))
    except (ValueError, ArithmeticError, RuntimeError, OSError) as error:
        Path("problem.txt").write_text(f"{error}. Check input scaling, response variation and component count.",encoding="utf8")
        sys.exit(2)
