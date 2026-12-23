"""Independent sample-space eigensystem check for finite transformed assays."""
import csv
from pathlib import Path

import numpy as np


def tables(path):
    with Path(path).open(encoding="utf-8", newline="") as source:
        yield from csv.reader(source, delimiter="\t", strict=True)


def matrix(path):
    stream = tables(path)
    header = next(stream)[1:]
    ids, values = [], []
    for row in stream:
        ids.append(row[0])
        values.append(np.asarray(row[1:], dtype=np.float64))
    return header, ids, np.asarray(values)


def maximum(a, b):
    assert a.shape == b.shape
    assert np.array_equal(np.isnan(a), np.isnan(b))
    keep = ~np.isnan(a)
    assert np.isfinite(a[keep]).all() and np.isfinite(b[keep]).all()
    return float(np.abs(a[keep] - b[keep]).max(initial=0))


def eigensystem(assay, scores, selected, pcs, fractions):
    """Compare with eigenvectors of the sample Gram matrix, never Java or R loadings."""
    var = assay.var(axis=1, ddof=1)
    top = np.argsort(-var, kind="stable")[:len(selected)]
    assert np.array_equal(top, selected)
    x = assay[top]
    x -= x.mean(axis=1, keepdims=True)
    gram = x.T @ x
    w, vectors = np.linalg.eigh(gram)
    ix = -np.asarray(pcs, dtype=int)
    if not np.trace(gram):
        assert np.isnan(fractions).all() and not np.any(scores)
        return dict(fraction=0., score=0.)
    assert np.all(w[ix] > 0)
    points = vectors[:, ix] * np.sqrt(w[ix])
    points *= np.where((points * scores).sum(axis=0) < 0, -1, 1)
    err = dict(fraction=maximum(w[ix] / np.trace(gram), fractions),
               score=maximum(points, scores))
    assert err["fraction"] < 1e-10 and err["score"] < 1e-7, err
    return err
