# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent DOM/REC predictions for the generated 600-person controls only."""

import csv
import importlib.util
import math
from pathlib import Path
from struct import unpack
import zlib

import numpy as np
from scipy.stats import chi2


# Share the independently fitted QT, score and Firth models. Read the raw
# genotype states here because a dosage alone cannot identify a homozygote.
_spec = importlib.util.spec_from_file_location(
    "regenie_bgen_independent", Path(__file__).resolve().parents[1] / "regenie_bgen/independent.py")
_base = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_base)


def _bed(folder, ids, male):
    fam = [line.split() for line in (folder / "example.fam").read_text().splitlines()]
    bim = [line.split() for line in (folder / "example.bim").read_text().splitlines()]
    if ([f"{r[0]}_{r[1]}" for r in fam] != ids or len(bim) != 24
            or not np.array_equal([int(r[4]) for r in fam], np.where(male, 1, 2))):
        raise ValueError("BED sample identities, sex or variant count differ from the generated panel")
    raw = (folder / "example.bed").read_bytes()
    if raw[:3] != b"\x6c\x1b\x01":
        raise ValueError("Expected SNP-major PLINK BED")
    bits = np.unpackbits(np.frombuffer(raw, np.uint8, offset=3), bitorder="little")
    calls = bits.reshape(len(bim), len(ids), 2) @ np.array([1, 2])
    for (chrom, name, _, pos, a, b), g in zip(bim, calls, strict=True):
        # Codes 00, 10, 11 identify first homozygote, heterozygote, second homozygote.
        key = dict(CHROM=chrom, GENPOS=int(pos), ID=name)
        yield key, (a, b), g != 1, (g == 0).astype(int), (g == 2).astype(int), 1


def _bgen(folder, ids, case):
    """Read unphased layout 2 probabilities in their original integer units."""
    bits = case["bits"]
    filename = {8: "example.bgen", 16: "example16.bgen"}[bits]
    if case["missing"]:
        filename = "missing.bgen"
    with (folder / filename).open("rb") as stream:
        def number(size=4):
            return int.from_bytes(stream.read(size), "little")

        def string(size=2):
            return stream.read(number(size)).decode("ascii")

        offset, length, m, n, magic, flags = unpack("<4I4sI", stream.read(24))
        if (length, m, n, magic, flags) != (20, 24, len(ids), b"bgen", 9 + ((bits == 16) << 31)):
            raise ValueError("Unexpected synthetic BGEN header")
        if flags >> 31:
            if number() != offset - length or number() != n or [string() for _ in ids] != ids:
                raise ValueError("Embedded sample list differs from the Oxford sample")
        if stream.tell() != offset + 4:
            raise ValueError("Unexpected BGEN offset")
        for j in range(m):
            marker, rsid, chrom, pos = string(), string(), string(), number()
            if marker != f"v{j}" or rsid != f"r{j}" or number(2) != 2:
                raise ValueError("Expected the generated biallelic controls in order")
            alleles = string(4), string(4)
            size, raw = number(), number()
            block = zlib.decompress(stream.read(size - 4))
            if (len(block) != raw or raw != 10 + n * (1 + bits // 4)
                    or unpack("<IHBB", block[:8]) != (n, 2, 2, 2)
                    or block[8+n:10+n] != bytes((0, bits))):
                raise ValueError(f"Unexpected diploid BGEN record at {rsid}")
            ploidy = np.frombuffer(block, np.uint8, n, 8)
            called = ploidy == 2
            expected = [10] if case["missing"] and j == 0 else []
            if np.flatnonzero(~called).tolist() != expected or np.any(ploidy[~called] != 130):
                raise ValueError(f"Unexpected missing calls at {rsid}")
            values = np.frombuffer(block, "<u1" if bits == 8 else "<u2", 2*n, 10+n)
            aa, ab = values.astype(np.int64).reshape(n, 2).T
            unit = 2**bits - 1
            if np.any(aa + ab > unit):
                raise ValueError(f"Invalid posterior probability at {rsid}")
            key = dict(CHROM=chrom, GENPOS=pos, ID=rsid)
            yield key, alleles, called, aa, ab, unit
        if stream.read(1):
            raise ValueError("Trailing bytes in synthetic BGEN")


def _predict(data, version, case, legacy=False):
    """Predict every output without reading either program's results.

    The optional v2.2.4 diagnostic replays its Oxford header and fast 8-bit
    missing-call indexing on this exact generated sample only.
    """
    ids, keep, male, y, x, offsets = _base._inputs(data, case)
    if (ids != [f"f{i}_i{i}" for i in range(600)] or not keep.all()
            or not np.array_equal(male, np.arange(600) % 2 == 0) or case["skip"]):
        raise ValueError("Expected only the generated combined, compensated sample")
    first, binary = case["order"] == "first", case["trait"] == "BT"
    test = {"dominant": "DOM", "recessive": "REC"}[case["test"]]
    bgen = case["format"] == "bgen"
    replay = legacy and bgen and version == "2.2.4"
    if replay:
        # Both Oxford header lines were counted as nonmale before the first sample.
        male = np.r_[False, False, male[:-2]]
    lower, upper = {"b37": (2699521, 154931043), "b38": (2781480, 155701382)}[case["build"]]
    tables = {f"{name}.tsv": [] for name in ("inheritance", "x-variants", "results", "excluded")}
    if bgen:
        tables["dosages.tsv"] = []
    corrected = restricted = imputed = 0
    nulls = {}
    variants = _bgen(data, ids, case) if bgen else _bed(data, ids, male)
    for key, alleles, called, aa, ab, unit in variants:
        chrom, pos = key["CHROM"], key["GENPOS"]
        ref, alt = alleles if first else alleles[::-1]
        bb = unit - aa - ab
        hom = bb if first else aa
        dose = 2 * hom + ab
        n = int(called.sum())
        region = None
        if chrom == "23":
            region = "PAR1" if pos < lower else "PAR2" if pos > upper else "NONPAR"
            if version in ("2.2.4", "3.1.1"):
                region = "LEGACY_X"
        single = male & (region in ("NONPAR", "LEGACY_X"))
        copies = 2 - single.astype(int)
        an = int(copies[called].sum())
        ac = (copies[called] @ dose[called]) / (2 * unit)
        mac = min(ac, an - ac)

        def frequency(use):
            return dose[use].sum() / (2 * unit * use.sum()) if use.any() else "NA"

        af = frequency(called)
        audit = dict(key, N_OBSERVED=n, AN=an, AC=ac, MAC=mac,
                     A1FREQ=af, MEAN_DOSAGE=2*af if n else "NA")
        if region:
            het = "NA" if bgen else (single & called & (ab == 1)).sum()
            tables["x-variants.tsv"].append(dict(audit, REGION=region, N_MALE=(male & called).sum(),
                                                 N_HET_MALE=het))
        if bgen:
            # E[D²] - E[D]² in integer units before division.
            variance = ((4 * hom + ab) * unit - dose**2)[called].sum() / unit**2
            info = "NA" if not n else 1. if af in (0., 1.) else 1 - variance / (2*n*af*(1-af))
            audit.update(BITS=case["bits"], POSTERIOR_VARIANCE_SUM=variance, INFO=info)
            if binary:
                cases, controls = called & (y == 1), called & (y == 0)
                audit.update(N_CASES=cases.sum(), N_CONTROLS=controls.sum(),
                             A1FREQ_CASES=frequency(cases), A1FREQ_CONTROLS=frequency(controls))
            tables["dosages.tsv"].append(audit)

        model = hom if test == "REC" else hom + ab
        total = model[called].sum() / unit
        mean = total / n if n else "NA"
        minor = ("YES" if 2 * ac <= an else "NO") if n else "NA"
        tables["inheritance.tsv"].append(dict(key, ALLELE1=alt, TEST=test, N_OBSERVED=n,
            MODEL_SUM=total, MODEL_MEAN=mean, HOM_ALLELE1=hom[called].sum()/unit, ALLELE1_IS_MINOR=minor))
        reason = None
        if n == 0:
            reason = "NO_CALLS"
        elif mac == 0:
            reason = "MONOMORPHIC"
        elif mac < case["mac"]:
            reason = "LOW_MAC"
        elif bgen and case["info"] is not None and info < case["info"]:
            reason = "LOW_INFO"
        elif test == "REC" and case["min_homs"] is not None and total < case["min_homs"]:
            reason = "LOW_HOMS"
        elif mean < 1e-6:
            reason = "LOW_MODEL_MEAN"
        if reason is None:
            g = np.where(called, model / unit, mean)
            if replay and case["bits"] == 8 and not called.all():
                # v2.2.4 Geno.cpp:2127-2145 skips an index increment and
                # leaves the tail of the original additive vector intact.
                g = np.where(called, dose / unit, np.nan)
                g[:n] = model[called] / unit
                g[np.isnan(g)] = np.nansum(g) / n
            offset = offsets[chrom]
            if binary:
                if chrom not in nulls:
                    nulls[chrom] = _base._fit(y, x, offset, np.zeros(x.shape[1]), penalized=False)
                result, subset = _base._bt(y, x, offset, g, mac, case["correction"], nulls[chrom])
                restricted += int(subset)
            else:
                result = _base._qt(y, x, offset, g)
            if result is None:
                reason = "NO_RESIDUAL_VARIANCE"
        if reason is not None:
            excluded = dict(key, N_OBSERVED=n, MAC=mac, REASON=reason)
            if bgen:
                excluded["INFO"] = info
            tables["excluded.tsv"].append(excluded)
            continue
        imputed += len(y) - n
        if binary and result["CORRECTION"] != "SCORE":
            corrected += 1
        row = dict(key, ALLELE0=ref, ALLELE1=alt, A1FREQ=af, N=n, TEST=test,
                   LOG10P=-chi2.logsf(result["CHISQ"], 1)/math.log(10), **result)
        if bgen:
            row["INFO"] = "NA" if version != "2.2.4" and info < 0 else info
        tables["results.tsv"].append(row)
    return tables, dict(corrected=corrected, carrier_restricted=restricted, imputed=imputed)


def check_case(data: Path, dest: Path, version: str, case: dict) -> dict:
    """Check the complete Java output, including audit rows for rejected markers."""
    tables, counts = _predict(data, version, case)
    errors = {}
    for file, expected in tables.items():
        with (dest / file).open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            fields = set(expected[0]) if expected else {"CHROM", "GENPOS", "ID", "N_OBSERVED", "MAC", "REASON"}
            if not expected and case["format"] == "bgen":
                fields.add("INFO")
            if not reader.fieldnames or len(reader.fieldnames) != len(fields) or set(reader.fieldnames) != fields:
                raise ValueError(f"{version} {case['name']} {file} unexpected fields {reader.fieldnames}")
            for target, actual in zip(expected, reader, strict=True):
                context = f"{version} {case['name']} {file} {target['ID']}"
                if set(actual) != fields or None in actual.values():
                    raise ValueError(f"{context} unexpected field count")
                for field, ref in target.items():
                    if isinstance(ref, str):
                        match = actual[field] == ref
                    else:
                        delta = abs(float(ref) - float(actual[field]))
                        errors[field] = max(errors.get(field, 0.), delta)
                        tol = 1e-11 if field in ("AC", "MAC", "POSTERIOR_VARIANCE_SUM",
                                                "MODEL_SUM", "HOM_ALLELE1") else 1e-12
                        if field in ("BETA", "SE", "CHISQ", "LOG10P", "SCORE_LOG10P"):
                            tol = 1e-10 if target.get("CORRECTION", "SCORE") == "SCORE" else 1e-8
                        match = delta <= tol
                    if not match:
                        raise ValueError(f"{context} {field} expected {ref}, got {actual[field]}")
    if case["format"] == "bed" and (dest / "dosages.tsv").exists():
        raise ValueError("Unexpected BGEN audit for a hard-call panel")
    return dict(rows=len(tables["results.tsv"]), excluded=len(tables["excluded.tsv"]),
                x_rows=len(tables["x-variants.tsv"]), dosages=len(tables.get("dosages.tsv", ())),
                inheritance=len(tables["inheritance.tsv"]), max_abs=max(errors.values()),
                max_abs_by_field=errors, **counts)
