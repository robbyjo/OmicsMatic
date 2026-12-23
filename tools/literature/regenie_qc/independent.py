# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks for the two autosomal shards of the generated panel QC fixture."""

import csv
import importlib.util
from collections import Counter
from decimal import Decimal
from fractions import Fraction
from functools import lru_cache
from io import BytesIO
from math import comb, isclose, isfinite, log
from pathlib import Path
import struct
import zlib


def require(ok, message):
    if not ok:
        raise ValueError(message)


def lines(path):
    return path.read_text(encoding="utf-8").splitlines()


def table(path, header):
    names, *body = lines(path)
    require(names.split("\t") == header.split(), f"Check {path.name} header")
    for line in body:
        yield dict(zip(header.split(), line.split("\t"), strict=True))


def decode(path, chromosome, moments=False):
    """Read both IDs, ordered alleles and unphased 8-bit masses directly from BGEN."""
    stream = BytesIO(path.read_bytes())

    def number(n):
        return int.from_bytes(stream.read(n), "little")

    def string(n=2):
        return stream.read(number(n)).decode("ascii")

    offset, length, count, n, magic, flags = struct.unpack("<4I4sI", stream.read(24))
    require((offset, length, count, n, magic, flags) == (20, 20, 20, 804, b"bgen", 9),
            f"Unexpected synthetic BGEN header in {path.name}")
    for _ in range(count):
        snpid, rsid, chrom, position = string(), string(), string(), number(4)
        require(chrom == chromosome and number(2) == 2, f"Check marker {rsid} origin")
        first, second = string(4), string(4)
        packed, size = number(4), number(4)
        block = zlib.decompress(stream.read(packed - 4))
        require(len(block) == size == 10 + 3*n and struct.unpack("<IHBB", block[:8]) == (n, 2, 2, 2)
                and block[8+n:10+n] == bytes([0, 8]), f"Check {rsid} probabilities")
        doses, hard, variance = [], [], []
        for ploidy, (aa, ab) in zip(block[8:8+n], struct.iter_unpack("BB", block[10+n:]), strict=True):
            require(ploidy in (2, 130) and aa + ab <= 255 and (ploidy == 2 or aa + ab == 0),
                    f"Invalid call at {rsid}")
            if ploidy == 130:
                doses.append(None)
                hard.append(None)
                variance.append(0)
                continue
            # Count the second allele in units of 1/255. A 0.1 hard-call gap
            # is inclusive, assessed independently using integer comparisons.
            d = 510 - 2*aa - ab
            doses.append(d)
            bb = 255 - aa - ab
            variance.append(aa*ab + ab*bb + 4*aa*bb)
            nearest = (d + 127) // 255
            hard.append(nearest if 10 * abs(d - 255*nearest) <= 255 else None)
        item = (chrom, snpid, rsid, str(position), first, second), doses, hard
        yield (*item, variance) if moments else item
    require(not stream.read(1), f"Trailing bytes in {path.name}")


@lru_cache(maxsize=128)
def hwe(aa, ab, bb):
    """Two-sided exact test by counting chromosome arrangements, without a floating recurrence."""
    n, copies = aa + ab + bb, 2*aa + ab

    def arrangements(h):
        # Choose h heterozygotes, the phase within each, then the AA homozygotes.
        return comb(n, h) * (1 << h) * comb(n-h, (copies-h)//2)

    observed = arrangements(ab)
    masses = [arrangements(h) for h in range(copies % 2, min(copies, 2*n-copies)+1, 2)]
    total = comb(2*n, copies)
    require(sum(masses) == total, "Check conditional HWE count")
    return Fraction(sum(m for m in masses if m <= observed), total)


def metric(value):
    return None if value in (".", "NA") else Decimal(value)


def check_panel(data: Path, qc: Path, profile: str):
    """Compare samples, calls, strict cutoffs, all reasons and both ordered selection files."""
    hard_qc = profile in ("r038-hrc", "r038-topmed")
    require(hard_qc or profile in ("r040-ukb", "p250-ukb"), f"Unknown profile {profile}")
    roster = lines(data / "example.sample")
    require(roster[:2] == ["ID_1 ID_2 missing sex", "0 0 0 D"], "Check Oxford header")
    ids = [line.split()[:2] for line in roster[2:]]
    require(ids == [[f"f{i}", f"i{i}"] for i in range(804)], "Check synthetic sample order")
    omit = lines(data / "omit.txt")
    require(omit == ["i0", "i803"], "Unexpected participant omissions")
    markers = []
    for shard in table(data / "panels.tsv", "chrom bgen mfi"):
        decoded = decode(data / shard["bgen"], shard["chrom"])
        for (key, doses, hard), mfi in zip(decoded, lines(data / shard["mfi"]), strict=True):
            snp, rs, pos, a, b, maf, minor, info = mfi.split()
            require(key == (shard["chrom"], snp, rs, pos, a, b) and minor in (a, b), f"MFI alignment {rs}")
            markers.append((key, doses, hard, metric(info), metric(maf)))
    require([key[0] for key, *_ in markers] == ["1"]*20 + ["2"]*20, "Check shard order")
    samples = table(qc / "samples.tsv", "fid iid hard_missing markers decision")
    keep, kept = [], []
    sample_decisions = Counter()
    for i, ((fid, iid), sample) in enumerate(zip(ids, samples, strict=True)):
        missing = sum(hard[i] is None for _, _, hard, *_ in markers)
        reason = "omitted" if iid in omit else "keep"
        if reason == "keep" and hard_qc and missing * 20 >= len(markers):
            reason = "missing_ge_0.05"
        require(list(sample.values()) == [fid, iid, str(missing) if hard_qc else "NA", str(len(markers)), reason],
                f"Check {profile} sample {iid}")
        sample_decisions[reason] += 1
        if reason == "keep":
            keep.append(fid + "\t" + iid)
            kept.append(i)
    require(lines(qc / "keep.tsv") == keep, f"Check {profile} keep.tsv")

    header = ("chrom snpid rsid position allele1 allele2 info panel_maf dosage_maf observed "
              "hom1 het hom2 hard_missing hwe decision")
    selected = []
    variant_decisions = Counter()
    max_abs_maf = max_abs_hwe = 0.
    for (key, doses, hard, info, maf), row in zip(markers, table(qc / "variants.tsv", header), strict=True):
        context = f"{profile} {key[2]}"
        require(tuple(row.values())[:6] == key, f"Marker identity {context}")
        for name, expected in (("info", info), ("panel_maf", maf)):
            require(row[name] == "NA" if expected is None else Decimal(row[name]) == expected,
                    f"External {name} {context}")
        observed = [doses[i] for i in kept if doses[i] is not None]
        frequency = Fraction(sum(observed), 510 * len(observed))
        dosage_maf = min(frequency, 1-frequency)
        error = abs(float(dosage_maf) - float(row["dosage_maf"]))
        require(row["observed"] == str(len(observed)) and error < 1e-15, f"Observed dosages {context}")
        max_abs_maf = max(max_abs_maf, error)
        reasons = []
        if info is None:
            reasons.append("missing_info")
        elif info <= Decimal("0.3" if hard_qc else "0.7"):
            reasons.append("info")
        if profile != "p250-ukb":
            chosen = dosage_maf if profile == "r038-topmed" else maf
            if chosen is None:
                reasons.append("missing_maf")
            elif chosen <= Fraction(1, 10000 if hard_qc else 100):
                reasons.append("maf")
        if hard_qc:
            counts = Counter(hard[i] for i in kept)
            a, h, b, missing = [counts[k] for k in (0, 1, 2, None)]
            require(list(row.values())[10:14] == list(map(str, (a, h, b, missing))), f"Hard calls {context}")
            exact, reported = hwe(a, h, b), float(row["hwe"])
            require(isfinite(reported) and isclose(reported, float(exact), rel_tol=1e-12), f"HWE {context}")
            max_abs_hwe = max(max_abs_hwe, abs(reported - float(exact)))
            if missing * 10 >= len(kept):
                reasons.append("hard_missing")
            if exact <= Fraction(1, 10**8):
                reasons.append("hwe")
        else:
            require(list(row.values())[10:15] == ["NA"]*5, f"Unexpected hard-call fields {context}")
        reason = ",".join(reasons) or "keep"
        require(row["decision"] == reason, f"Expected {reason} at {context}, found {row['decision']}")
        variant_decisions[reason] += 1
        if not reasons:
            selected.append(key[1 if profile in ("r038-topmed", "r040-ukb") else 2])
    require(lines(qc / "extract.txt") == selected, f"Check {profile} extract.txt")
    return dict(samples=len(ids), samples_kept=len(kept), variants=len(markers), variants_kept=len(selected),
                sample_decisions=dict(sample_decisions), variant_decisions=dict(variant_decisions),
                hwe_tests=len(markers) if hard_qc else 0, max_abs_hwe=max_abs_hwe, max_abs_maf=max_abs_maf)


@lru_cache(maxsize=1)
def _models():
    # The sibling BGEN reference reuses regenie_x's independent SciPy score-equation solver.
    spec = importlib.util.spec_from_file_location(
        "regenie_bgen_independent", Path(__file__).resolve().parents[1] / "regenie_bgen/independent.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _design(data, case):
    """Use the independent, prespecified sample set from the upstream controls."""
    import numpy as np

    ids = ["_".join(r.split()[:2]) for r in lines(data / "example.sample")[2:]]
    selected = ["_".join(r.split()) for r in lines(data / (case["profile"] + ".keep"))]
    set_selected = set(selected)
    keep = [i for i, key in enumerate(ids) if key in set_selected]
    require(len(ids) == len(set(ids)) == 804 and [ids[i] for i in keep] == selected,
            "Unexpected synthetic keep list")

    def align(file, name):
        header, *rows = [s.split() for s in lines(data / file)]
        k = header.index(name)
        values = {f"{r[0]}_{r[1]}": float(r[k]) for r in rows}
        require(len(values) == len(rows) and set(values) == set(ids), f"Check {file} sample labels")
        return np.array([values[key] for key in selected])

    trait = case["trait"]
    y, age = align("phenotypes.txt", trait), align("covar.txt", "AGE")
    x = np.column_stack((np.ones_like(y), (age - age.mean()) / age.std()))
    header, *rows = [s.split() for s in lines(data / (trait + ".loco"))]
    row, = [r for r in rows if r[0] == str(case["shard"])]
    offsets = dict(zip(header[1:], map(float, row[1:]), strict=True))
    require(header[0] == "FID_IID" and len(offsets) == len(ids) and set(offsets) == set(ids),
            "Check LOCO sample labels")
    return keep, y, x, np.array([offsets[key] for key in selected])


def check_fit(data: Path, dest: Path, case: dict) -> dict:
    """Refit associations from the original synthetic panel, then inspect all Java tables."""
    import numpy as np
    from scipy.stats import chi2

    model = _models()
    keep, y, x, offset = _design(data, case)
    binary = case["trait"] == "BT"
    if binary:
        null = model._fit(y, x, offset, np.zeros(x.shape[1]), penalized=False)
    shard = str(case["shard"])
    extract = lines(data / f"{case['profile']}-{shard}.extract")
    results, excluded, audit = [], [], []
    corrected = imputed = 0
    for key, doses, _, variance in decode(data / f"chr{shard}.bgen", shard, moments=True):
        chrom, snpid, rsid, pos, first, second = key
        marker = rsid if case["id_field"] == "rsid" else snpid
        item = dict(CHROM=chrom, GENPOS=pos, ID=marker)
        ref_first = case["order"] == "first"
        ref, alt = (first, second) if ref_first else (second, first)
        present = np.array([doses[i] is not None for i in keep])
        units = np.array([doses[i] if doses[i] is not None else 0 for i in keep])
        if not ref_first:
            units = np.where(present, 510 - units, 0)
        n = int(present.sum())
        ac = int(units.sum()) / 255
        mac = min(ac, 2*n - ac)
        af = ac / (2*n)
        v = sum(variance[i] for i in keep) / 255**2
        info = 1 - v / (2*n*af*(1-af))
        details = dict(item, BITS=8, N_OBSERVED=n, AN=2*n, AC=ac, MAC=mac, A1FREQ=af,
                       MEAN_DOSAGE=ac/n, POSTERIOR_VARIANCE_SUM=v, INFO=info)
        if binary:
            for label, mask in (("CASES", y == 1), ("CONTROLS", y == 0)):
                count = int((present & mask).sum())
                details["N_" + label] = count
                details["A1FREQ_" + label] = int(units[mask].sum()) / (510*count)
        audit.append(details)
        reason = "PANEL_QC" if rsid not in extract else "LOW_MAC" if mac < case["mac"] else None
        if reason:
            excluded.append(dict(item, N_OBSERVED=n, MAC=mac, INFO=info, REASON=reason))
            continue
        g = np.where(present, units / 255., ac/n)
        imputed += len(keep) - n
        if binary:
            result, subset = model._bt(y, x, offset, g, mac, case["correction"], null)
            require(not subset, "Unexpected carrier restriction in the generated panel")
            corrected += int(result["CORRECTION"] != "SCORE")
        else:
            result = model._qt(y, x, offset, g)
        results.append(dict(item, ALLELE0=ref, ALLELE1=alt, N=n, TEST="ADD", INFO=info, A1FREQ=af,
                            LOG10P=-chi2.logsf(result["CHISQ"], 1) / log(10), **result))

    errors = {}
    for name, targets in (("results", results), ("dosages", audit), ("excluded", excluded)):
        file = dest / (name + ".tsv")
        with file.open(encoding="utf-8", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            require(reader.fieldnames and len(reader.fieldnames) == len(targets[0])
                    and set(reader.fieldnames) == set(targets[0]), f"Check {file} columns")
            for target, actual in zip(targets, reader, strict=True):
                context = f"{case['name']} {name} {target['ID']}"
                require(set(actual) == set(target) and None not in actual.values(), f"Check {context} width")
                for col, value in target.items():
                    if isinstance(value, str):
                        require(value == actual[col], f"{context} {col} expected {value}, got {actual[col]}")
                        continue
                    error = abs(float(actual[col]) - float(value))
                    errors[col] = max(errors.get(col, 0.), error)
                    tolerance = 1e-11 if col in ("AC", "MAC", "POSTERIOR_VARIANCE_SUM") else 1e-12
                    if col in ("BETA", "SE", "CHISQ", "LOG10P", "SCORE_LOG10P"):
                        tolerance = 1e-8 if target.get("CORRECTION") == "FIRTH_APPROX" else 1e-10
                    require(error <= tolerance, f"{context} {col} expected {value}, got {actual[col]}")
    return dict(rows=len(results), max_abs=max(errors.values()), corrected=corrected, imputed=imputed,
                excluded=len(excluded), dosages=len(audit), max_abs_by_field=errors)
