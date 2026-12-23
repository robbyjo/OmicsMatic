"""Check the randomized fit against the complete mean-imputed BED operator."""
import csv
from pathlib import Path

import numpy as np


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def checked(a, b, limit=1e-10):
    assert a.shape == b.shape
    difference = float(np.max(np.abs(a-b)))
    assert difference <= limit, difference
    return difference


def inspect(settings, dest, target):
    def pcs(data):
        return np.array([[float(r[f"PC{j+1}"]) for j in range(k)] for r in data])

    k = int(settings["components"])
    prefix = str(settings["bfile"])
    ids = [tuple(line.split()[:2]) for line in Path(prefix+".fam").read_text().splitlines()]
    roles = {(r["fid"], r["iid"]): r for r in read(settings["samples"])}
    fitted = [i for i,key in enumerate(ids) if roles[key]["fit"] == "yes"]
    freq = [i for i,key in enumerate(ids) if roles[key]["frequency_reference"] == "yes"]
    choose = set(settings["variants"].read_text().splitlines())
    markers = [line.split() for line in Path(prefix+".bim").read_text().splitlines()]
    selected = [i for i,m in enumerate(markers) if m[1] in choose]
    m = len(selected)
    assert m == len(choose)
    packed = np.fromfile(prefix+".bed", dtype=np.uint8)
    assert packed[:3].tolist() == [108,27,1]
    bits = np.unpackbits(packed[3:].reshape(len(markers),-1)[selected], axis=1, bitorder="little")[:, :2*len(ids)]
    x = np.array([2.,np.nan,1.,0.])[bits[:,::2] + 2*bits[:,1::2]]
    p = np.nanmean(x[:,freq], axis=1)/2
    assert np.all((p > 0) & (p < 1))
    z = np.nan_to_num((x - 2*p[:,None])/np.sqrt(2*p*(1-p))[:,None])
    basis = z[:,fitted]
    scores = read(dest/"eigenvectors.tsv")
    assert [(r["fid"],r["iid"]) for r in scores] == [ids[i] for i in fitted]
    v = pcs(scores)
    values = np.array([float(r["eigenvalue"]) for r in read(dest/"eigenvalues.tsv")])
    coef = (basis @ v) / (m*values)
    weights = read(dest/"projection-weights.tsv")
    assert [r["variant"] for r in weights] == [markers[i][1] for i in selected]
    checked(p, np.array([float(r["frequency"]) for r in weights]), 1e-15)
    metric = checked(coef, pcs(weights))
    residual = np.linalg.norm(basis.T @ coef - v, axis=0)/np.linalg.norm(v, axis=0)
    audit = read(dest/"eigen-quality.tsv")
    assert all(r["accepted"] == "true" for r in audit)
    quality = checked(residual, np.array([float(r["relative_residual"]) for r in audit]))
    assert max(residual) <= float(settings["maximum-relative-eigen-residual"])
    if len(fitted) > m:
        # Recover right singular vectors from the smaller marker-space eigensystem.
        full, left = np.linalg.eigh((basis @ basis.T)/m)
        assert full[-k] > 0
        exact = (basis.T @ left[:,::-1][:,:k])/np.sqrt(m*full[::-1][:k])
    else:
        full, exact = np.linalg.eigh((basis.T @ basis)/m)
        exact = exact[:,::-1][:,:k]
    checked(exact.T @ exact, np.eye(k))
    result = dict(max_coefficient_error=metric, max_residual_error=quality,
                  max_relative_residual=float(residual.max()),
                  max_relative_eigenvalue_difference_from_exact=float(np.max(abs(values/full[::-1][:k]-1))),
                  smallest_principal_cosine_to_exact=float(np.linalg.svd(exact.T @ v,compute_uv=False).min()),
                  projected=0)
    if target is not None:
        roster = [(r["fid"],r["iid"]) for r in read(target)]
        targets = [ids.index(r) for r in roster]
        assert not set(targets).intersection(fitted)
        actual = read(dest/"projected.tsv")
        assert [(r["fid"],r["iid"]) for r in actual] == roster
        observed = np.isfinite(x[:,targets]).sum(axis=0)
        assert [int(r["observed_variants"]) for r in actual] == observed.tolist()
        assert [r["status"] for r in actual] == ["COMPLETE" if n==m else "PARTIALLY_IMPUTED" for n in observed]
        result.update(projected=len(targets), max_projection_error=checked(z[:,targets].T @ coef, pcs(actual)))
    return result
