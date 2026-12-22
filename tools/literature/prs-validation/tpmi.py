# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare matched PRS performance estimates from the R037 TPMI supplement."""

from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
from pathlib import Path
import sys
from urllib.request import urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emmax_study_tables import Workbook


BOOK = ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx",
        2093726, "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7")
MODELS = ("LDpred2", "Lassosum2", "PRS-CS", "SBayesR", "MegaPRS", "PRSmix+")
SETTINGS = (("", "PRS"), ("_adjusted", "PRS+sex+age+array"),
            ("_adjusted_pc", "PRS+sex+age+array+PC"))
FIELDS = ("panel", "metric", "trait", "model", "estimate")


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _sheet(book, number, model):
    name = f"Table.S{number}"
    lines = iter(book.rows(name))
    title, sections, labels = [next(lines)[1] for _ in range(3)]
    _check(title["A"].strip() == f"Table S{number}. The performance of PRS models from {model}",
           f"{name} model changed")
    code, trait = "BC" if number == 14 else "AB"
    _check(labels[code] == "Phecode/abbr." and labels[trait] == "Disease/trait", f"{name} IDs")
    if number == 11:
        _check(labels["C"] == "phi", "Table.S11 missing PRS-CS phi")
    if number == 14:
        _check(labels["A"] == "Group", "Table.S14 missing cluster assignments")

    # The extra phi and group fields move all metric columns by one.
    cols = "DEFGHIJKLMNOPQRS" if number in (11, 14) else "CDEFGHIJKLMNOPQR"
    _check([sections[c] for c in cols[::6]] == ["AUC", "r2", "partial R2 for PRS"],
           f"{name} metric sections changed")
    for i, (_, setting) in enumerate(SETTINGS):
        a, se = cols[2*i:2*i+2]
        r, p = cols[6+2*i:8+2*i]
        _check([labels[a], labels[se], labels[r], labels[p]] ==
               [setting, setting + ".SE", setting, setting + ".p-value"], f"{name} {setting} labels")
    partial = [labels[c].strip() for c in cols[12:14]]
    _check(partial[0].startswith("p-value") == (number in (12, 13, 14)),
           f"{name} partial R2 labels changed")

    data, seen = {}, set()
    bounded = Counter()
    for n, row in lines:
        key = row[code], row[trait]
        _check(all(key) and key[0] not in seen, f"{name} missing or repeated trait at row {n}")
        seen.add(key[0])
        binary = cols[0] in row
        _check(all((c in row) == binary for c in cols[:6]), f"{name} incomplete AUC at row {n}")
        for c, value in row.items():
            if value.startswith("<"):
                _check(value == "<1E-300", f"{name} unexpected P bound at {c}{n}")
                bounded[c] += 1
        values = {}
        for i, (suffix, _) in enumerate(SETTINGS):
            if binary:
                values[suffix, "auc"] = row[cols[2*i]]
            values[suffix, "r2"] = row[cols[6+2*i]]
        _check(all(0 <= Decimal(x) <= 1 for x in values.values()), f"{name} invalid estimate at row {n}")
        data[key] = (values, row[cols[7]], row.get("A") if number == 14 else None)
    _check(sum(bounded.values()) == (39, 33, 41, 13, 18, 22)[number-9], f"{name} P bounds")
    binary_count = sum(("", "auc") in values for values, _, _ in data.values())
    _check((binary_count, len(data)-binary_count) == ((44, 13) if number == 14 else (265, 24)),
           f"{name} unexpected outcome counts")
    info = dict(model=model, title=title["A"].strip(), rows=len(data), binary=binary_count,
                quantitative=len(data)-binary_count, bounded_p_by_column=dict(bounded),
                metric_columns={"auc": list(cols[:6:2]), "r2": list(cols[6:12:2])},
                partial_r2_first_headers=partial)
    return data, info


def _extract(book):
    tables, sheets = {}, {}
    for number, model in enumerate(MODELS, 9):
        tables[model], sheets[f"Table.S{number}"] = _sheet(book, number, model)
    base, mix = tables["LDpred2"], tables["PRSmix+"]
    for model, data in tables.items():
        _check(data.keys() <= base.keys() if model == "PRSmix+" else data.keys() == base.keys(),
               f"{model} trait code or name mismatch")
        _check(all(values.keys() == base[key][0].keys() for key, (values, _, _) in data.items()),
               f"{model} metric or outcome mismatch")

    single, paired = [], []
    hits, significant = 0, 0
    for key, (values, p, _) in base.items():
        binary = ("", "auc") in values
        if binary and Decimal(values["", "auc"]) > Decimal("0.55"):
            hits += 1
            # The adjacent P concerns PRS-only R2. A printed upper bound stays a bound.
            if p == "<1E-300" or Decimal(p) < Decimal("0.05"):
                significant += 1
        for suffix, metric in values:
            panel = ("binary" if binary else "quantitative") + suffix
            for model in MODELS[:-1]:
                single.append((panel, metric, key[0], model, tables[model][key][0][suffix, metric]))
    _check((hits, significant) == (105, 105), "LDpred2 AUC and companion R2 P check changed")

    groups = Counter()
    for key, (values, _, group) in mix.items():
        for suffix, metric in values:
            if suffix:
                continue
            groups[group, metric] += 1
            # 'All' repeats each trait once for the reported across-cluster paired comparison.
            for panel in (group, "All"):
                for model in ("LDpred2", "PRSmix+"):
                    paired.append((panel, metric, key[0], model, tables[model][key][0]["", metric]))
    counts = {g: {m: groups[g, m] for m in ("auc", "r2")} for g in ("Group1", "Group2", "Group3")}
    _check(list(counts.values()) == [dict(auc=17, r2=27), dict(auc=17, r2=17), dict(auc=10, r2=13)],
           "Table.S14 group sizes changed")
    _check((len(single), len(paired)) == (8310, 404), "Unexpected panel lengths")
    info = dict(source=BOOK[0], name=BOOK[0].rsplit("/", 1)[1], bytes=BOOK[1], sha256=BOOK[2],
                sheets=sheets, models=list(MODELS), groups=counts, single_rows=len(single),
                mix_rows=len(paired), settings=dict(SETTINGS), ldpred2_auc_gt_055=hits,
                ldpred2_auc_gt_055_and_r2_p_lt_005=significant,
                warnings=[
                    "Partial R2 excluded. S12, S13 and S14 reverse the first two partial R2 labels versus S9–S11.",
                    "Keep <1E-300 entries as bounds. The companion P refers to R2. An AUC test requires separate evidence.",
                    "All repeats the Group1–3 traits. Do not pool those rows twice. R2 includes both outcome kinds.",
                    "Adjusted estimates include covariates. Compare only within a panel and metric.",
                ])
    return single, paired, info


def prepare(root: Path):
    """Write single.tsv and mix.tsv once. Return source and panel metadata."""
    paths = root / "single.tsv", root / "mix.tsv"
    for path in paths:
        if path.exists():
            raise FileExistsError(f"Choose a new verification directory. Found {path.name}")
    with urlopen(BOOK[0], timeout=120) as response:
        raw = response.read(BOOK[1] + 1)
    _check(len(raw) == BOOK[1] and hashlib.sha256(raw).hexdigest() == BOOK[2],
           "R037 workbook size or SHA-256 changed")
    book = Workbook(io.BytesIO(raw))
    try:
        single, mix, info = _extract(book)
    finally:
        book.zip.close()
    root.mkdir(parents=True, exist_ok=True)
    for path, records in zip(paths, (single, mix)):
        with path.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(FIELDS)
            writer.writerows(records)
    return info
