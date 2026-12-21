# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the public UKB chrX height slices for R051's four-component model.

Source: https://github.com/yufugen/DC_GWAS/tree/9d04a76cdc4f6ed10ecb72c916f2a6c4f9df0da0/sex_bias_analysis
01_prep_gwas_input_STAN.R selects by SNP membership, joins and filters.
02_STAN_sex_bias_X.R selects CHR 23 and scales both beta and SE in each sex
by sqrt(2*A1FREQ*(1-A1FREQ)). This file exports scaled SE. The model squares it.
"""
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from io import StringIO
import math
from pathlib import Path


_KEYS = ("SNP", "CHR", "BP", "ALLELE1", "ALLELE0")
_COLUMNS = (*_KEYS, "A1FREQ", "BETA", "SE", "P_BOLT_LMM_INF")
_HEADER = ("id", "female_beta", "female_se", "male_beta", "male_se")


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _read(refs, sex):
    name = f"UKB_{sex}.height.bgen.stats.chrX.tsv"
    raw = (refs / name).read_bytes()
    reader = csv.DictReader(StringIO(raw.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE)
    header = reader.fieldnames or []
    _check(len(header) == len(set(header)) and set(_COLUMNS) <= set(header), f"Check BOLT header in {name}")
    rows = []
    for i, row in enumerate(reader, 2):
        _check(None not in row and None not in row.values(), f"Check {name} column count at line {i}")
        _check(row["CHR"] == "23" and all(row[k] for k in _KEYS), f"Check chrX key in {name} at line {i}")
        rows.append(row)
    _check(rows, f"Empty BOLT slice {name}")
    return rows, {"file": name, "rows": len(rows), "sha256": sha256(raw).hexdigest()}


def _key(row):
    return tuple(row[k] for k in _KEYS)


def _index(rows):
    index = defaultdict(list)
    for row in rows:
        index[_key(row)].append(row)
    return index


def _join(female, male, combined):
    # Keep the order and multiplicity of left_join(combined, left_join(female, male)).
    # A missing left-join match remains missing until after MAF and duplicate filtering.
    f, m = _index(female), _index(male)
    for row in combined:
        key = _key(row)
        if key not in f:
            yield row, None, None
        else:
            for fr in f[key]:
                for mr in m.get(key, (None,)):
                    yield row, fr, mr


def _keep(row):
    if row["A1FREQ"] in ("", "NA", "NaN"):
        return False
    freq = float(row["A1FREQ"])
    _check(0 <= freq <= 1, f"Invalid combined A1FREQ for {row['SNP']}")
    # Use the same binary64 subtraction as the R script, including at A1FREQ=0.99.
    return (freq if freq < 0.5 else 1 - freq) > 0.01


def _scale(row):
    freq, beta, se = (float(row[k]) for k in ("A1FREQ", "BETA", "SE"))
    _check(0 < freq < 1 and math.isfinite(beta) and math.isfinite(se) and se > 0,
           f"Invalid sex-specific A1FREQ, BETA or SE for {row['SNP']}")
    scale = math.sqrt(2 * freq * (1 - freq))
    return beta * scale, se * scale


def prepare(refs: Path, dest: Path) -> dict:
    """Write height.tsv in combined-file order and return an audit of the supplied slices."""
    female, fs = _read(refs, "female")
    male, ms = _read(refs, "male")
    combined, cs = _read(refs, "sex_combined")
    _check(len(female) == len(male) == len(combined), "Unequal selected SNP counts across BOLT slices")
    for i, (f, m, c) in enumerate(zip(female, male, combined), 2):
        _check(f["SNP"] == m["SNP"] == c["SNP"], f"Selected SNP order mismatch at line {i}")
    joined = list(_join(female, male, combined))
    passing = [triple for triple in joined if _keep(triple[0])]
    counts = Counter(c["SNP"] for c, _, _ in passing)
    duplicates = sorted(snp for snp, n in counts.items() if n > 1)
    rows = []
    for c, f, m in passing:
        snp = c["SNP"]
        if counts[snp] != 1:
            continue
        _check(f is not None and m is not None, f"Unmatched retained marker {snp}. Check BP and allele order.")
        rows.append((snp, *_scale(f), *_scale(m)))
    _check(rows, "No eligible UKB height markers in the chrX slices")
    with (dest / "height.tsv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(_HEADER)
        writer.writerows(rows)
    return dict(inputs=[fs, ms, cs], joined=len(joined), removed_maf=len(joined) - len(passing),
                duplicate_ids=duplicates, removed_duplicate_rows=len(passing) - len(rows), rows=len(rows),
                order="SNP order matched in all three slices. Combined file order retained.",
                filter="Combined MAF > 0.01, then remove every occurrence of duplicated SNP IDs.",
                scaling="02_STAN_sex_bias_X.R multiplies beta and SE by sqrt(2*f*(1-f)) per sex, f=A1FREQ.",
                limitations=[
                    "SNP membership in full_chr_qc_ld_table_noMHC.txt was applied upstream of these slices.",
                    "The authors subset CHR 23 after genome-wide filtering. These chrX slices cannot check "
                    "genome-wide SNP order or detect IDs duplicated across chromosomes.",
                ])
