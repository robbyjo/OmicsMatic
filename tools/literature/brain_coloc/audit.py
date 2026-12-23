# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent check of P183's published tables and the Java study summaries."""

import csv
import hashlib
import runpy
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path

SHEET = runpy.run_path(str(Path(__file__).resolve().parents[1] / "revel" / "workbook.py"))["sheet"]
SHA256 = "eaf581e1bedb4e451610a9d96a235564b80e2b92d73e47f98589b06a9d033e70"
METHODS = ("SMR", "COLOC", "TWAS", "OPERA_1x", "OPERA_2x")
REPORTED = {"s4_trait_loci": 72, "s5_trait_loci": 1038, "lncrna": 795, "novel": 402,
            "pcg": 678, "scz_lncrna": 176, "scz_novel": 81, "scz_pcg": 173,
            "scz_loci": 104, "s6_probes": 8}


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def text(value):
    return str(value).lower() if isinstance(value, bool) else str(value)


def compare(path, header, records, *, by_metric=False):
    with path.open(encoding="utf-8", newline="") as stream:
        actual = csv.reader(stream, delimiter="\t", strict=True)
        require(next(actual, None) == list(header), f"{path.name} header mismatch")
        expected = ([text(v) for v in row] for row in records)
        if by_metric:
            expected, actual = sorted(expected), sorted(actual)
        for i, (want, got) in enumerate(zip_longest(expected, actual), 2):
            if want != got:
                raise ValueError(f"{path.name} record {i}: expected {want!r}, got {got!r}")


def original(workbook, directory, table, count):
    rows = iter(SHEET(workbook, table + 1))
    next(rows)  # merged title
    header = next(rows)
    records = [{name: row[col] for col, name in header.items()} for row in rows]
    require(len(records) == count, f"Unexpected S{table} length")
    compare(directory / f"s{table}.tsv", header.values(), (r.values() for r in records))
    return records


def key(row):
    return row["trait_name"], row["GWAS_Locus"]


def linked_key(row):
    return (*key(row), row["GeneID"])


def evidence(row):
    return any(row[m] != "NA" for m in METHODS if m != "TWAS")


def kind(row):
    return "lncrna" if row["type"].startswith("lncRNA_") else row["type"].lower()


def outside_mhc(row):
    return row["Is_in_MHC"] == "0"


def physical_mhc(row):
    chrom, pos = row["GWAS_Locus"].split(":")
    return chrom == "chr6" and 25_000_000 <= int(pos) <= 34_000_000


def genes(rows):
    selected = [r for r in rows if int(r["Score"]) >= 2 and kind(r) != "others"]
    scz = [r for r in selected if r["trait_name"] == "SCZ"]
    result = {"scz_loci": len({r["GWAS_Locus"] for r in scz if r["GWAS_Locus"] != "NA"})}
    for prefix, group in (("", selected), ("scz_", scz)):
        result[prefix + "novel"] = len({r["GeneID"] for r in group if r["type"] == "lncRNA_Novel"})
        for category in ("pcg", "lncrna"):
            result[prefix + category] = len({r["GeneID"] for r in group if kind(r) == category})
    return result


def audit(workbook, directory):
    """Validate the pinned workbook against the complete exported and derived tables."""
    require(hashlib.sha256(workbook.read_bytes()).hexdigest() == SHA256, "Restore the original P183 mmc2.xlsx")
    s4 = original(workbook, directory, 4, 141)
    s5 = original(workbook, directory, 5, 7767)
    s6 = original(workbook, directory, 6, 10)

    index, priorities = {}, []
    groups = defaultdict(list)
    mismatches = 0
    for i, r in enumerate(s5, 3):
        index[linked_key(r)] = (i, r)
        flags = [r[m] != "NA" for m in METHODS]
        votes, score = sum(flags), int(r["Score"])
        mismatches += votes != score
        priorities.append([i, r["trait_name"], r["GeneID"], r["type"], r["Is_in_MHC"],
                           *flags, votes, score, score >= 2, evidence(r)])
        if r["GWAS_Locus"] != "NA":
            groups[key(r)].append(r)
    require(len(index) == len(s5), "Ambiguous S5 trait, locus and gene key")
    compare(directory / "priorities.tsv",
            "source_row trait gene type mhc smr coloc twas opera_1x opera_2x votes reported_score "
            "prioritized signal_evidence".split(), priorities)

    links, changed = [], Counter()
    for i, r in enumerate(s4, 3):
        j, other = index[linked_key(r)]
        delta = ",".join(k for k in r if other[k] != r[k]) or "NONE"
        links.append((i, j, delta))
        changed[delta] += 1
    compare(directory / "s4-links.tsv", ["s4_row", "s5_row", "changed_fields"], links)

    listed = {key(r) for r in s4}
    signals = []
    kinds = ("pcg", "lncrna", "others")
    for pair, group in groups.items():
        leads = {r["GWAS_Locus_top_variant"] for r in group}
        require(len(leads) == 1, f"Inconsistent lead at {pair}")
        eligible = [r for r in group if outside_mhc(r)]
        counts = Counter(kind(r) for r in eligible)
        supported = Counter(kind(r) for r in eligible if evidence(r))
        signals.append([*pair, leads.pop(), pair in listed, len(group), len(group) - len(eligible),
                        *(counts[k] for k in kinds), *(supported[k] for k in kinds)])
    compare(directory / "signals.tsv",
            "trait locus lead in_s4 rows mhc_rows pcg lncrna others pcg_evidence lncrna_evidence "
            "others_evidence".split(), signals)

    non_mhc = list(filter(outside_mhc, s5))
    mapped = [r for r in non_mhc if r["GWAS_Locus"] != "NA"]
    coding, long_rna = ({key(r) for r in mapped if kind(r) == k and evidence(r)} for k in kinds[:2])
    exclusive = long_rna - coding
    require(listed <= exclusive, "Unexpected S4 key outside the S5 evidence set")
    summary = dict(
        s4_rows=len(s4), s4_trait_loci=len(listed), s4_loci=len({r["GWAS_Locus"] for r in s4}),
        s4_changed_rows=len(s4) - changed["NONE"], s4_twas_only=sum(not evidence(r) for r in s4),
        s5_rows=len(s5), s5_missing_locus=sum(r["GWAS_Locus"] == "NA" for r in s5),
        s5_mhc_rows=len(s5) - len(non_mhc), s5_other_rows=sum(kind(r) == "others" for r in s5),
        s5_trait_labels=len({r["trait_name"] for r in s5}), s5_loci=len({r["GWAS_Locus"] for r in mapped}),
        s5_trait_loci=len({key(r) for r in mapped}), s5_trait_loci_with_mhc=len(groups),
        s5_loci_with_mhc=len({locus for _, locus in groups}), s5_score_mismatches=mismatches,
        s5_mhc_discordance=sum(physical_mhc(r) != (r["Is_in_MHC"] == "1") for group in groups.values() for r in group),
        s5_pcg_evidence=len(coding), s5_lncrna_evidence=len(long_rna), s5_evidence_union=len(coding | long_rna),
        s5_lncrna_without_pcg=len(exclusive), s6_rows=len(s6), s6_probes=len({r["probeID"] for r in s6}),
        **genes(non_mhc), **{k + "_with_mhc": n for k, n in genes(s5).items()})
    differences = {k: {"observed": summary[k], "reported": n} for k, n in REPORTED.items() if summary[k] != n}
    metrics = [(k, value, REPORTED.get(k, "NA"),
                "DESCRIPTIVE" if k not in REPORTED else "DIFFERENT" if k in differences else "MATCH")
               for k, value in summary.items()]
    compare(directory / "summary.tsv", ["metric", "observed", "reported", "status"], metrics, by_metric=True)

    tables = dict(s4=s4, s5=s5, s6=s6, priorities=priorities, signals=signals, s4_links=links, summary=metrics)
    cells = {k: sum(map(len, values)) for k, values in tables.items()}
    return dict(cells=cells["s4"] + cells["s5"] + cells["s6"], table_cells=cells,
                table_rows={k: len(v) for k, v in tables.items()}, summary=summary,
                reported_differences=differences, changed_fields=dict(changed),
                extra_s5_lncrna_signals=len(exclusive - listed))
