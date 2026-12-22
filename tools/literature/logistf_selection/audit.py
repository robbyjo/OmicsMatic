# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit R040's published selection summaries, without fitting individual-level models.

Usage: python audit.py WORKBOOK.xlsx OUT.json
Requires Python 3.9+ and the original public supplementary workbook identified below.
"""
import argparse
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

SOURCE = {
    "doi": "10.1038/s41586-025-10054-6",
    "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12999510.1/41586_2025_10054_MOESM3_ESM.xlsx",
    "bytes": 3236225,
    "sha256": "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c",
}
COMBINED = "Combined on the Cauchy distribution"
JOINT = {"Joint (commonly-tested environments)", "Joint (all environments)"}
COMMON = {"Age", "Sex", "Ever-drinking", "Ever-smoking", "Current-smoking", "Physical activity"}
ENVIRONMENTS = {
    "BBJ1": COMMON | {"Japanese cuisine (Washoku)", "European cuisine", "Dairy products"},
    "UKB1": COMMON | {"Vegetable and fish", "Meat and cheese", "Tea and coffee"},
}
# S3 uses full names. S6 abbreviates diabetes and coronary artery disease.
DISEASES = {
    "Type 2 diabetes": "T2D", "Coronary artery disease": "CAD",
    **{x: x for x in ("Arrhythmia", "Dyslipidemia", "Stroke", "Cataract",
                      "Asthma", "Urolithiasis", "Pollinosis")},
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_tables(data):
    require(len(data) == SOURCE["bytes"] and hashlib.sha256(data).hexdigest() == SOURCE["sha256"],
            "Expected the unmodified publisher workbook at " + SOURCE["url"])
    # Pinned OpenXML members for TableS3, S6 and S20. Sheet IDs differ from file indices.
    with ZipFile(io.BytesIO(data)) as book:
        strings = ["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def sheet(number):
            root = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
            rows = {}
            for row in root.findall(".//{*}sheetData/{*}row"):
                fields = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v")
                    if value is not None:
                        if cell.get("t") == "s":
                            value = strings[int(value)]
                        fields[re.sub("[0-9]", "", cell.get("r"))] = value.strip()
                if fields:
                    rows[int(row.get("r"))] = fields
            return rows

        return sheet(4), sheet(7), sheet(21)


def summary(lengths):
    return {
        "sets": len(lengths), "terms": sum(lengths), "mean": sum(lengths) / len(lengths),
        "range": [min(lengths), max(lengths)],
        "sets_by_size": dict(sorted(Counter(lengths).items())),
    }


def audit(data):
    s3, s6, s20 = read_tables(data)
    diseases = [r["A"] for i, r in s3.items() if i >= 6 and "A" in r]
    require(len(diseases) == 9 and set(diseases) == set(DISEASES), "Unexpected S3 disease definitions")
    require(s6[4]["K"] == s6[4]["W"] == "G×E-contribution rank", "Missing S6 rank headers")
    groups = defaultdict(dict)
    for i, row in s6.items():
        if i < 5 or "J" not in row:
            continue
        key = row["A"] + "1", row["B"], row["C"], row["E"]
        require(row["J"] not in groups[key], f"S6 row {i} duplicates an environment")
        groups[key][row["J"]] = (i, row)

    discovery, replication, binary = [], [], []
    cohorts = Counter()
    selected_nonsignificant = []
    for (cohort, trait, locus, variant), group in groups.items():
        environments = ENVIRONMENTS[cohort]
        require(set(group) == environments | JOINT | {COMBINED}, f"Incomplete S6 group for {variant}")
        line, combined = group[COMBINED]
        require(float(combined["O"]) < 5e-8, f"S6 row {line} fails the discovery threshold")

        def ranked(column):
            pairs = sorted((int(r[column]), env) for env, (_, r) in group.items() if column in r)
            require(all(rank == j and env in environments for j, (rank, env) in enumerate(pairs, 1)),
                    f"Unexpected S6 rank in column {column} for row group {line}")
            return [env for _, env in pairs]

        ordered = ranked("K")
        repeat = ranked("W")
        discovery.append(len(ordered))
        replication.append(len(repeat))
        cohorts[cohort] += 1
        selected_nonsignificant.extend(group[e][0] for e in ordered if float(group[e][1]["O"]) >= 0.05)
        if trait in DISEASES.values():
            binary.append({
                "s6_row": line, "cohort": cohort, "trait": trait, "locus": locus, "variant": variant,
                "combined_p": combined["O"], "discovery": ordered, "replication": repeat,
                "single_environment_p": {e: group[e][1]["O"] for e in ordered},
            })
    require(cohorts == {"BBJ1": 36, "UKB1": 64}, "Unexpected S6 discovery totals")
    require(Counter(discovery) == {1: 26, 2: 35, 3: 21, 4: 12, 5: 4, 6: 1, 7: 1},
            "S6 discovery counts disagree with the 100 published sets, mean 2.4 and range 1–7")
    require(sum(replication) == 105 and replication.count(0) == 49, "Unexpected S6 replication ranks")
    require(len(selected_nonsignificant) == 24, "Unexpected count with single-environment P >= 0.05")
    binary_sizes = [len(b["discovery"]) for b in binary]
    require(len(binary) == 7 and sum(binary_sizes) == 15, "Unexpected binary discovery totals")

    # Match exact sentinels separately from same-locus signals at other variants.
    require(s20[4]["M"] == "G×E-contributing environments*", "Missing S20 ordered sets")
    phenotype_sizes, exact, other = [], [], []
    for i, row in s20.items():
        if i < 5 or "E" not in row:
            continue
        ordered = row["M"].split(", ")
        require(len(ordered) == len(set(ordered)) and set(ordered) <= ENVIRONMENTS[row["A"]],
                f"Unexpected S20 environments at row {i}")
        phenotype_sizes.append(len(ordered))
        for b in binary:
            if (b["cohort"], b["trait"], b["locus"]) != (row["A"], row["B"], row["C"]):
                continue
            pair = {"s6_row": b["s6_row"], "s20_row": i, "s20_variant": row["E"],
                    "ordered_environments_match": b["discovery"] == ordered}
            if b["variant"] == row["E"]:
                require(pair["ordered_environments_match"] and b["combined_p"] == row["K"],
                        f"S6 and S20 disagree at sentinel {row['E']}")
                exact.append(pair)
            else:
                other.append(pair)
    require(len(phenotype_sizes) == 20 and sum(phenotype_sizes) == 44, "Unexpected S20 totals")
    require(len(exact) == 3 and len(other) == 2, "Unexpected overlap of S6 and S20")
    return {
        "source": SOURCE,
        "scope": "Published aggregate ranks only. Individual data, backward Wald tests and add-back likelihood-ratio tests were not reconstructed.",
        "s3_diseases": diseases,
        "s6_discovery": {**summary(discovery), "by_cohort": dict(cohorts),
                         "ranked_terms_with_single_environment_p_ge_0.05": len(selected_nonsignificant)},
        "s6_replication": summary(replication),
        "s6_binary": {**summary(binary_sizes), "signals": binary},
        "s20": {**summary(phenotype_sizes), "exact_sentinels": exact,
                "same_locus_different_sentinels": other},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbook", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        report = audit(args.workbook.read_bytes())
        with args.output.open("x", encoding="utf-8", newline="\n") as out:
            json.dump(report, out, indent=2, ensure_ascii=False)
            out.write("\n")
    except (OSError, ValueError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
