# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks for the deterministic, diploid REGENIE BGEN controls only."""

import csv
import importlib.util
import math
from pathlib import Path
from struct import unpack
import zlib

import numpy as np
from scipy.special import expit
from scipy.stats import chi2


# Reuse the independent score-equation optimizer, not either implementation's
# fitted parameters or genotype reader. Both sibling scripts are named independent.
_spec = importlib.util.spec_from_file_location(
    "regenie_x_independent", Path(__file__).resolve().parents[1] / "regenie_x/independent.py")
_x = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_x)
_fit = _x._fit


def _variants(folder, bits, ids, first):
    """Decode the test BGENs directly. Work in integer probability units first."""
    if bits not in (8, 16):
        raise ValueError("Expected the 8-bit or 16-bit synthetic panel")
    with (folder / ("example.bgen" if bits == 8 else "example16.bgen")).open("rb") as stream:
        def number(size):
            return unpack("<H" if size == 2 else "<I", stream.read(size))[0]

        def text(size):
            return stream.read(number(size)).decode("ascii")

        offset, length, m, n, magic = unpack("<4I4s", stream.read(20))
        stream.seek(length)
        flags = number(4)
        if (m, n, magic, flags & 0x7fffffff) != (24, len(ids), b"bgen", 9):
            raise ValueError("Expected the zlib-compressed layout 2 controls")
        if flags >> 31:
            end = stream.tell() + number(4)
            if number(4) != n or [text(2) for _ in range(n)] != ids or stream.tell() != end:
                raise ValueError("Embedded sample identities differ from the Oxford sample")
        if stream.tell() != 4 + offset:
            raise ValueError("Unexpected BGEN header size")
        for j in range(m):
            _, rsid, chrom = text(2), text(2), text(2)
            pos = number(4)
            if number(2) != 2 or rsid != f"r{j}":
                raise ValueError("Expected the biallelic controls in marker order")
            alleles = text(4), text(4)
            size, raw_size = number(4), number(4)
            block = zlib.decompress(stream.read(size - 4))
            if (len(block) != raw_size or raw_size != 10 + n * (1 + bits // 4)
                    or unpack("<IHBB", block[:8]) != (n, 2, 2, 2)
                    or block[8+n:10+n] != bytes([0, bits])):
                raise ValueError(f"Unexpected genotype layout for {rsid}")
            ploidy = np.frombuffer(block, np.uint8, n, 8)
            codes = np.frombuffer(block, "<u1" if bits == 8 else "<u2", 2*n, 10+n)
            p0, p1 = codes.astype(np.int64).reshape(n, 2).T
            unit = (1 << bits) - 1
            p2 = unit - p0 - p1
            if np.any(p2 < 0) or np.any((ploidy & 127) != 2):
                raise ValueError(f"Invalid probability or copy count for {rsid}")
            # Var(D) = sum over unordered pairs of states of p_i p_j (i-j)^2.
            # This avoids subtracting two nearly equal rounded moments.
            variance = (p0*p1 + p1*p2 + 4*p0*p2) / unit**2
            dosage = (p1 + 2*(p2 if first else p0)) / unit
            dosage[ploidy >= 128] = np.nan
            chrom = chrom.removeprefix("chr")
            key = dict(CHROM="23" if chrom == "X" else str(int(chrom)), GENPOS=pos, ID=rsid)
            yield key, alleles if first else alleles[::-1], dosage, variance
        if stream.read(1):
            raise ValueError("Trailing bytes after the synthetic variants")


def _inputs(folder, case):
    def fields(file):
        return [line.split() for line in (folder / file).read_text(encoding="utf-8").splitlines()]

    def keys(rows):
        return [f"{row[0]}_{row[1]}" for row in rows]

    _, _, *sample = fields("example.sample")
    ids = keys(sample)
    sex = np.array([int(row[3]) for row in sample])
    if len(ids) != 600 or len(set(ids)) != 600 or not np.isin(sex, [1, 2]).all():
        raise ValueError("Unexpected synthetic sample")
    keep = {"combined": np.ones(len(ids), bool), "male": sex == 1, "female": sex == 2}[case["stratum"]]
    selected = np.asarray(ids)[keep]

    def align(file, col):
        header, *rows = fields(file)
        index = header.index(col)
        values = dict(zip(keys(rows), (float(r[index]) for r in rows), strict=True))
        if len(values) != len(rows):
            raise ValueError(f"Duplicate synthetic record in {file}")
        return np.array([values[key] for key in selected])

    y, age = align("phenotypes.txt", case["trait"]), align("covar.txt", "AGE")
    x = np.column_stack((np.ones_like(y), (age - age.mean()) / age.std()))
    header, *rows = fields(case["trait"] + ".loco")
    index = [header.index(key) for key in selected]
    offsets = {row[0]: np.asarray(row)[index].astype(float) for row in rows}
    return ids, keep, sex[keep] == 1, y, x, offsets


def _qt(y, x, offset, g):
    def residual(vector):
        return vector - x @ np.linalg.lstsq(x, vector, rcond=None)[0]

    df = len(y) - x.shape[1]
    v, marker = residual(y), residual(g)
    if np.linalg.norm(marker) <= 1e-10 * np.sqrt(len(y)):
        return None
    # Keep the association on the original trait scale. Predictions are
    # supplied in units of the covariate-adjusted standard deviation.
    outcome = v - np.sqrt((v @ v) / df) * offset
    beta = (marker @ outcome) / (marker @ marker)
    se = np.sqrt((outcome @ outcome) / (df * (marker @ marker)))
    return dict(BETA=beta, SE=se, CHISQ=(beta/se)**2)


def _bt(y, x, offset, g, mac, correction, null):
    nuisance, eta, _, _ = null
    prob = expit(eta)
    w = np.sqrt(prob * (1 - prob))
    projection = np.linalg.lstsq(w[:, None] * x, w * g, rcond=None)[0]
    residual = g - x @ projection
    score = residual @ (y - prob)
    information = np.linalg.norm(w * residual)**2
    if information < 1e-12:
        return None, False
    beta, se, stat = score/information, 1/np.sqrt(information), score**2/information
    initial = -chi2.logsf(stat, 1) / math.log(10)
    method, restricted = "SCORE", False
    if correction != "none" and chi2.sf(stat, 1) < .5:
        if correction == "firth":
            method = "FIRTH"
            full = np.column_stack((x, g))
            reduced = _fit(y, full, offset, nuisance)
            alternative = _fit(y, full, offset, np.r_[reduced[0], 0.])
        elif correction == "firth-approx":
            method = "FIRTH_APPROX"
            fixed = _fit(y, x, offset, nuisance)[1]
            minor = g if g.mean() <= 1 else 2 - g
            restricted = mac < 50 and np.count_nonzero(minor) <= len(y)/2
            use = minor > 1e-4 if restricted else np.ones(len(y), bool)
            marker = residual[use, None]
            reduced = _fit(y[use], marker, fixed[use], [])
            alternative = _fit(y[use], marker, fixed[use], [0.])
        else:
            raise ValueError("Unexpected Firth control")
        beta, se = alternative[0][-1], alternative[3]
        stat = 2 * (alternative[2] - reduced[2])
    return dict(BETA=beta, SE=se, CHISQ=stat, SCORE_LOG10P=initial, CORRECTION=method), restricted


def _predict(data, version, case):
    ids, keep, male, y, x, offsets = _inputs(data, case)
    first, binary = case["order"] == "first", case["trait"] == "BT"
    lower, upper = {"b37": (2699521, 154931043), "b38": (2781480, 155701382)}[case["build"]]
    tables = {f"{name}.tsv": [] for name in ("dosages", "x-variants", "results", "excluded")}
    corrected = restricted = imputed = 0
    nulls = {}
    for key, (ref, alt), d, var in _variants(data, case["bits"], ids, first):
        chrom, pos = key["CHROM"], key["GENPOS"]
        g = d[keep]
        called = np.isfinite(g)
        n = int(called.sum())
        region = None
        if chrom == "23":
            region = "PAR1" if pos < lower else "PAR2" if pos > upper else "NONPAR"
            if version in ("2.2.4", "3.1.1"):
                region = "LEGACY_X"
        copies = 2 - (male & (region in ("NONPAR", "LEGACY_X"))).astype(int)
        an = int(copies[called].sum())
        ac = (copies[called] @ g[called]) / 2
        mac = min(ac, an - ac)
        if case["skip"]:
            g *= copies / 2
        denominator = copies if case["skip"] else np.full(len(g), 2)

        def frequency(use):
            return g[use].sum() / denominator[use].sum() if use.any() else "NA"

        af = frequency(called)
        mean = g[called].mean() if n else "NA"
        variance = var[keep][called].sum()
        info = "NA" if not n else 1. if af in (0., 1.) else 1 - variance / (2*n*af*(1-af))
        audit = dict(key, N_OBSERVED=n, AN=an, AC=ac, MAC=mac, A1FREQ=af, MEAN_DOSAGE=mean)
        if region:
            tables["x-variants.tsv"].append(dict(audit, REGION=region, N_MALE=(male & called).sum(),
                                                 N_HET_MALE="NA"))
        audit.update(BITS=case["bits"], POSTERIOR_VARIANCE_SUM=variance, INFO=info)
        if binary:
            cases, controls = called & (y == 1), called & (y == 0)
            audit.update(N_CASES=cases.sum(), N_CONTROLS=controls.sum(),
                         A1FREQ_CASES=frequency(cases), A1FREQ_CONTROLS=frequency(controls))
        tables["dosages.tsv"].append(audit)
        reason = None
        if n == 0:
            reason = "NO_CALLS"
        elif mac == 0:
            reason = "MONOMORPHIC"
        elif mac < case["mac"]:
            reason = "LOW_MAC"
        elif case["info"] is not None and info < case["info"]:
            reason = "LOW_INFO"
        if reason is None:
            g[~called] = mean
            offset = offsets[chrom]
            if binary:
                if chrom not in nulls:
                    nulls[chrom] = _fit(y, x, offset, np.zeros(x.shape[1]), penalized=False)
                result, subset = _bt(y, x, offset, g, mac, case["correction"], nulls[chrom])
                restricted += int(subset)
            else:
                result = _qt(y, x, offset, g)
            if result is None:
                reason = "NO_RESIDUAL_VARIANCE"
        if reason is not None:
            tables["excluded.tsv"].append(dict(key, N_OBSERVED=n, MAC=mac, INFO=info, REASON=reason))
            continue
        imputed += len(y) - n
        if binary and result["CORRECTION"] != "SCORE":
            corrected += 1
        # Keep signed INFO in the audit even when the release prints NA.
        reported = "NA" if version != "2.2.4" and info < 0 else info
        tables["results.tsv"].append(dict(key, ALLELE0=ref, ALLELE1=alt, A1FREQ=af, INFO=reported, N=n,
                                          TEST="ADD", LOG10P=-chi2.logsf(result["CHISQ"], 1)/math.log(10),
                                          **result))
    return tables, dict(corrected=corrected, carrier_restricted=restricted, imputed=imputed)


def check_case(data: Path, dest: Path, version: str, case: dict) -> dict:
    """Derive the full prediction before comparing any of the four Java tables."""
    tables, counts = _predict(data, version, case)
    errors = {}
    for file, expected in tables.items():
        with (dest / file).open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            for target, actual in zip(expected, reader, strict=True):
                context = f"{version} {case['name']} {file} {target['ID']}"
                if set(target) != set(actual) or len(reader.fieldnames) != len(target):
                    raise ValueError(f"{context} unexpected fields {reader.fieldnames}")
                for field, ref in target.items():
                    if isinstance(ref, str):
                        match = actual[field] == ref
                    else:
                        delta = abs(float(ref) - float(actual[field]))
                        errors[field] = max(errors.get(field, 0.), delta)
                        tol = 1e-11 if field in ("AC", "MAC", "POSTERIOR_VARIANCE_SUM") else 1e-12
                        if field in ("BETA", "SE", "CHISQ", "LOG10P", "SCORE_LOG10P"):
                            tol = 1e-10 if target.get("CORRECTION", "SCORE") == "SCORE" else 1e-8
                        match = delta <= tol
                    if not match:
                        raise ValueError(f"{context} {field} expected {ref}, got {actual[field]}")
    return dict(rows=len(tables["results.tsv"]), excluded=len(tables["excluded.tsv"]),
                x_rows=len(tables["x-variants.tsv"]), dosages=len(tables["dosages.tsv"]),
                max_abs=max(errors.values()), max_abs_by_field=errors, **counts)
