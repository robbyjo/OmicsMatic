# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent binary-trait checks on the synthetic REGENIE X panel only."""

import csv
import math
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares
from scipy.special import expit, log_expit
from scipy.stats import chi2


def _fit(y, design, offset, start, penalized=True):
    """Find a stationary maximum via numerically differentiated score equations.

    The length of start determines the free parameters. Even when the last
    coefficient is fixed at zero, its design column enters Jeffreys' penalty.
    """
    active = design[:, :len(start)]

    def evaluate(b):
        eta = offset + active @ b
        p = expit(eta)
        w = p * (1 - p)
        info = design.T @ (w[:, None] * design)
        sign, logdet = np.linalg.slogdet(info)
        if sign <= 0:
            raise ValueError("Singular synthetic binary information")
        likelihood = log_expit((2*y - 1)*eta).sum()
        score = y - p
        if penalized:
            likelihood += .5 * logdet
            leverage = w * np.einsum("ij,ji->i", design, np.linalg.solve(info, design.T))
            score += leverage * (.5 - p)
        return active.T @ score, eta, likelihood, info

    if len(start):
        fit = least_squares(lambda b: evaluate(b)[0], start, jac="3-point",
                            ftol=1e-13, xtol=1e-13, gtol=1e-13)
        curvature = (fit.jac + fit.jac.T) / 2
        if not fit.success or np.max(np.abs(fit.fun)) > 1e-8 or np.linalg.eigvalsh(curvature)[-1] >= 0:
            raise ValueError("No stationary binary likelihood maximum in the independent check")
        start = fit.x
    _, eta, likelihood, info = evaluate(start)
    return np.asarray(start), eta, likelihood, np.sqrt(np.linalg.inv(info)[-1, -1])


def _inputs(folder, version, case):
    def fields(name):
        return [line.split() for line in (folder / name).read_text(encoding="utf-8").splitlines()]

    fam, bim = fields("example.fam"), fields("example.bim")
    ids = [f"{row[0]}_{row[1]}" for row in fam]
    sex = np.array([int(row[4]) for row in fam])
    n = len(ids)
    if len(set(ids)) != n or len(bim) != 21 or n != 600:
        raise ValueError("Unexpected synthetic sample or marker panel")
    include = {"combined": np.ones(n, bool), "male": sex == 1,
               "female": sex != 1 if version == "2.2.4" else sex == 2}[case["stratum"]]
    keys = np.asarray(ids)[include]

    def align(file, col):
        header, *rows = fields(file)
        table = {f"{row[0]}_{row[1]}": float(row[header.index(col)]) for row in rows}
        return np.array([table[key] for key in keys])

    y, ages = align("phenotypes.txt", "BT"), align("covar.txt", "AGE")
    design = np.column_stack((np.ones_like(y), (ages - ages.mean()) / ages.std()))
    header, *rows = fields("BT.loco")
    index = [header.index(key) for key in keys]
    offsets = {row[0]: np.asarray(row)[index].astype(float) for row in rows}
    data = (folder / "example.bed").read_bytes()
    if data[:3] != b"\x6c\x1b\x01":
        raise ValueError("Expected SNP-major BED")
    bits = np.unpackbits(np.frombuffer(data, np.uint8, offset=3), bitorder="little")
    codes = bits.reshape(len(bim), n, 2) @ np.array([1, 2])
    dosage = np.array([2, np.nan, 1, 0])[codes[:, include]]
    if case["order"] == "first":
        dosage = 2 - dosage
    return bim, sex[include], y, design, offsets, dosage


def _logp(stat):
    return -chi2.logsf(stat, 1) / math.log(10)


def check_binary(data: Path, dest: Path, version: str, case: dict) -> dict:
    """Calculate every expected row before opening the Java output files."""
    if case["trait"] != "BT":
        raise ValueError("Expected a BT control")
    bim, sex, y, x, offsets, dosage = _inputs(data, version, case)
    lower, upper = {"b37": (2699521, 154931043), "b38": (2781480, 155701382)}[case["build"]]
    male = sex == 1
    predicted = {"results.tsv": [], "excluded.tsv": [], "x-variants.tsv": []}
    nulls = {}
    corrected = restricted = 0
    for (chrom, name, _, position, a1, a2), g in zip(bim, dosage, strict=True):
        row = dict(CHROM=chrom, GENPOS=position, ID=name)
        valid = np.isfinite(g)
        n = int(valid.sum())
        total = np.nansum(g)
        freq = total / (2*n)
        mac = min(total, 2*n - total)
        if chrom == "23":
            region = "PAR1" if int(position) < lower else "PAR2" if int(position) > upper else "NONPAR"
            if version in ("2.2.4", "3.1.1"):
                region = "LEGACY_X"
            single = male & (region in ("NONPAR", "LEGACY_X"))
            copies = 2 - single.astype(int)
            an = copies[valid].sum()
            ac = copies[valid] @ g[valid] / 2
            mac = min(ac, an - ac)
            het = (single & (g == 1)).sum()
            if case["skip"]:
                g = g * copies / 2
                freq = ac / an
            predicted["x-variants.tsv"].append(dict(
                row, REGION=region, N_OBSERVED=n, N_MALE=(valid & male).sum(),
                N_HET_MALE=het,
                AN=an, AC=ac, MAC=mac, A1FREQ=freq, MEAN_DOSAGE=np.nanmean(g)))
        if mac == 0 or mac < case["mac"]:
            predicted["excluded.tsv"].append(dict(row, N_OBSERVED=n, MAC=mac,
                                                   REASON="MONOMORPHIC" if mac == 0 else "LOW_MAC"))
            continue

        offset = offsets[chrom]
        if chrom not in nulls:
            nulls[chrom] = _fit(y, x, offset, np.zeros(x.shape[1]), penalized=False)
        nuisance, eta, _, _ = nulls[chrom]
        p = expit(eta)
        weight = np.sqrt(p * (1 - p))
        g = np.where(valid, g, np.nanmean(g))
        projection = np.linalg.lstsq(weight[:, None] * x, weight * g, rcond=None)[0]
        residual = g - x @ projection
        u = residual @ (y - p)
        info = np.linalg.norm(weight * residual) ** 2
        beta, se, stat = u / info, 1 / np.sqrt(info), u**2 / info
        initial = _logp(stat)
        method = "SCORE"
        # Both correction controls use --pThresh 0.5. Determine the branch
        # from the independent, unrounded score test for each marker.
        if case["correction"] != "none" and chi2.sf(stat, 1) < .5:
            corrected += 1
            if case["correction"] == "firth":
                method = "FIRTH"
                full = np.column_stack((x, g))
                reduced = _fit(y, full, offset, nuisance)
                alternative = _fit(y, full, offset, np.r_[reduced[0], 0.])
            elif case["correction"] == "firth-approx":
                method = "FIRTH_APPROX"
                fixed = _fit(y, x, offset, nuisance)[1]
                minor = g if g.mean() <= 1 else 2 - g
                use = np.ones(len(y), bool)
                if mac < 50 and np.count_nonzero(minor) <= len(y) / 2:
                    restricted += 1
                    use = minor > 1e-4
                marker = residual[use, None]
                reduced = _fit(y[use], marker, fixed[use], [])
                alternative = _fit(y[use], marker, fixed[use], [0.])
            else:
                raise ValueError("Unexpected correction")
            beta, se = alternative[0][-1], alternative[3]
            stat = 2 * (alternative[2] - reduced[2])
        ref, alt = (a1, a2) if case["order"] == "first" else (a2, a1)
        predicted["results.tsv"].append(dict(
            row, ALLELE0=ref, ALLELE1=alt, A1FREQ=freq, N=n, TEST="ADD", BETA=beta,
            SE=se, CHISQ=stat, LOG10P=_logp(stat), SCORE_LOG10P=initial, CORRECTION=method))

    errors = {}
    for file, expected in predicted.items():
        with (dest / file).open(encoding="utf-8", newline="") as stream:
            for target, actual in zip(expected, csv.DictReader(stream, delimiter="\t"), strict=True):
                for field, ref in target.items():
                    if isinstance(ref, str):
                        match = actual[field] == ref
                    else:
                        delta = abs(float(ref) - float(actual[field]))
                        errors[field] = max(errors.get(field, 0.), delta)
                        tol = 1e-12
                        if field in ("BETA", "SE", "CHISQ", "LOG10P"):
                            tol = 1e-10 if target["CORRECTION"] == "SCORE" else 1e-8
                        match = delta <= tol
                    if not match:
                        raise ValueError(f"{version} {case['name']}: {file} {target['ID']} "
                                         f"{field} expected {ref}, got {actual[field]}")
    return dict(check_count=len(predicted["results.tsv"]), max_abs=max(errors.values()),
                max_abs_by_field=errors, corrected=corrected, carrier_restricted=restricted,
                excluded=len(predicted["excluded.tsv"]), x_rows=len(predicted["x-variants.tsv"]))
