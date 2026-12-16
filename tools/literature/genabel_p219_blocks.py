#!/usr/bin/env python3
"""Independent Gaussian ML for the observed singleton/twin blocks in GSE90124."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(path, names, values):
    with path.open("w", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(names)
        out.writerows(values)


def build_design(data, design_type="full"):
    names = ["(Intercept)", "age", "bmi"]
    cols = [np.ones(len(data)), *[np.array([float(r[key]) for r in data]) for key in names[1:]]]
    for factor in (("chip", "position") if design_type == "full" else ()):
        levels = sorted(set(r[factor] for r in data))
        for level in levels[1:]:
            cols.append(np.array([float(r[factor] == level) for r in data]))
            names.append(factor + level)
    design = np.array(cols).T
    if np.linalg.matrix_rank(design) != design.shape[1]:
        raise ValueError("Aliased columns in the full observed-data design")
    return names, design


def run(phenotypes, pedigree, trait, fixed, dest, design_type="full"):
    d = rows(phenotypes)
    ids = [row["id"] for row in d]
    k = rows(pedigree)
    assert [row["id"] for row in k] == ids
    a = 2 * np.array([[float(row[s]) for s in ids] for row in k])
    assert np.array_equal(a, a.T) and np.all(np.diag(a) == 1)
    i, j = np.where(np.triu(a, 1) > 0)
    assert len(set([*i, *j])) == 2*len(i) and set(a[i,j]).issubset({0.5, 1.0})
    terms, x = build_design(d, design_type)
    y = np.array([float(row[trait]) for row in d])
    assert np.all(np.isfinite(y))
    n = len(y)

    def apply(v, r):
        # Positive-definite inverse of each unrelated singleton or known twin pair.
        w = v.copy()
        q = r if v.ndim == 1 else r[:,None]
        w[i] = (v[i]-q*v[j])/(1-q*q)
        w[j] = (v[j]-q*v[i])/(1-q*q)
        return w

    def evaluate(h):
        r = a[i,j]*h
        def whiten(z):
            w = z.copy()
            t = r if z.ndim == 1 else r[:,None]
            shared = (z[i]+z[j])/np.sqrt(1+t)
            separate = (z[i]-z[j])/np.sqrt(1-t)
            w[i] = .5*(shared+separate)
            w[j] = .5*(shared-separate)
            return w
        # QR/SVD on whitened observations avoids squaring the design condition number.
        beta = np.linalg.lstsq(whiten(x), whiten(y), rcond=None)[0]
        residual = y-x@beta
        qr = apply(residual,r)
        v = float(residual@qr/n)
        return n*np.log(v)+np.log1p(-r*r).sum()+n, v, beta, residual, qr, r

    if fixed == "free":
        grid = np.unique(np.r_[np.linspace(0,.99,41),1-10.**-np.arange(2.,9.)])
        profile = [evaluate(h)[0] for h in grid]
        candidates = [grid[0], grid[-1]]
        for k in range(1, len(grid)-1):
            if profile[k] <= min(profile[k-1], profile[k+1]):
                fit = minimize_scalar(lambda t: evaluate(t)[0], bounds=(grid[k-1],grid[k+1]),
                                      method="bounded",options={"xatol":1e-13})
                assert fit.success
                candidates.append(fit.x)
        h = min(candidates,key=lambda t:evaluate(t)[0])
    else:
        h = float(fixed)
    ll,v,beta,res,qres,r = evaluate(h)
    qbar = (n-2*len(i)+np.sum(2/(1-r*r)))/n
    uncor = res.copy()
    uncor[i] = .5*((res[i]+res[j])/np.sqrt(1+r)+(res[i]-res[j])/np.sqrt(1-r))
    uncor[j] = .5*((res[j]+res[i])/np.sqrt(1+r)+(res[j]-res[i])/np.sqrt(1-r))
    gr = uncor*np.sqrt(h/(1-(1-h)*qbar)) if h>0 else np.full(n,np.nan)
    dest.mkdir(parents=True, exist_ok=False)
    if fixed == "free":
        write(dest/"profile.tsv", ["h2","minus_twice_loglik_constant_omitted"], zip(grid,profile))
    write(dest/"fit.tsv",["n","h2","total_variance","genetic_variance","environmental_variance","minimum"],[[n,h,v,h*v,(1-h)*v,ll]])
    write(dest/"fixed-effects.tsv",["term","estimate"],zip(terms,beta))
    write(dest/"residuals.tsv",["id","measured","residualY","pgresidualY","grresidualY"],zip(ids,np.ones(n,int),res,(1-h)*qres,gr))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for x in ("phenotypes","pedigree"):
        cli.add_argument(x,type=Path)
    cli.add_argument("trait")
    cli.add_argument("fixed",help="'free' or a fixed variance-component fraction")
    cli.add_argument("dest",type=Path)
    cli.add_argument("--design-type", choices=["full", "age-bmi"], default="full")
    run(**vars(cli.parse_args()))
