"""Compare Table S12 pair summaries with Extended Data Fig. 4 on a private study host."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
import re

from openpyxl import load_workbook

EXPECTED = "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"
FIELDS = [
    "Sample ID1",
    "SNP1",
    "1240kCov1",
    "Status1",
    "Region1",
    "Sample ID2",
    "SNP2",
    "1240kCov2",
    "Status2",
    "Region2",
    "Within/Cross site",
    "Assigned kinships",
    "Data (either sample)",
    "max_IBD",
    "sum_IBD>8",
    "n_IBD>8",
    "sum_IBD>12",
    "n_IBD>12",
    "sum_IBD>16",
    "n_IBD>16",
    "sum_IBD>20",
    "n_IBD>20",
    "Note",
]


def normalized_site(name):
    return re.sub(r"[^a-z0-9]", "", name.casefold())


def published_categories(row, names):
    ids = (str(row[0]), str(row[5]))
    if not all(ids) or ids[0] == ids[1]:
        raise ValueError("Expected two different individuals in each S12 data row.")
    labels = []
    for site, status in ((row[4], row[3]), (row[9], row[8])):
        # The publisher's sheet marks the third status with a punctuation-only placeholder.
        if isinstance(status, str) and re.fullmatch(r"\W+", status):
            status = "NR"
        if status not in {"Sacrificed", "Tomb owner", "NR"}:
            raise ValueError(
                "Unexpected status. Inspect the private source before assigning an NR category."
            )
        key = normalized_site(site)
        labels.append((names.get(key, site), status))
    return tuple(sorted(zip(ids, labels)))


def read_summary(workbook, sites):
    if sha256(workbook.read_bytes()).hexdigest() != EXPECTED:
        raise ValueError("Expected the published P071 original workbook.")
    book = load_workbook(workbook, read_only=True, data_only=True)
    sheet = book["S12.IBD"]
    sheet.reset_dimensions()
    iterator = sheet.iter_rows(
        min_row=2, max_row=3612, max_col=len(FIELDS), values_only=True
    )
    if list(next(iterator)) != FIELDS:
        raise ValueError("The S12 heading row has changed.")
    result = []
    diagnostics = Counter()
    names = {normalized_site(site): site for site, size in sites}
    for row in iterator:
        if not any(v is not None for v in row):
            continue
        if (
            row[0] is None
            or row[5] is None
            or not all(
                isinstance(row[k], (float, int))
                for k in (2, 7, 13, 14, 15, 16, 17, 18, 19, 20, 21)
            )
        ):
            raise ValueError("Unexpected incomplete S12 data row.")
        low = min(row[2], row[7])
        if row[12] not in {">1x", "0.5~1x"}:
            raise ValueError("A published coverage-batch label changed.")
        participants = published_categories(row, names)
        counts = tuple(row[k] for k in (15, 17, 19, 21))
        sums = tuple(row[k] for k in (14, 16, 18, 20))
        if any(c < 0 or int(c) != c for c in counts):
            raise ValueError("Invalid S12 segment count.")
        diagnostics["rows"] += 1
        diagnostics["table_batch_differs_from_strict_numeric_high"] += (
            row[12] == ">1x"
        ) != (low > 1)
        diagnostics["table_batch_differs_from_inclusive_numeric_high"] += (
            row[12] == ">1x"
        ) != (low >= 1)
        diagnostics["threshold_counts_nonmonotone"] += int(
            any(a < b for a, b in zip(counts, counts[1:]))
        )
        diagnostics["threshold_totals_nonmonotone"] += int(
            any(a + 1e-8 < b for a, b in zip(sums, sums[1:]))
        )
        diagnostics["same_threshold_count_maximum_disagreement"] += int(
            any(
                (n > 0) != (row[13] > cutoff)
                for n, cutoff in zip(counts, (8, 12, 16, 20))
            )
        )
        result.append((participants, low, row[12], counts[:2]))
    book.close()
    return result, diagnostics


def select_pairs(data, mode):
    pairs = {}
    members = {}
    repeats = Counter()
    for participants, low, label, counts in data:
        include = {
            "table-high": label == ">1x",
            "numeric-strict": low > 1,
            "numeric-inclusive": low >= 1,
        }[mode]
        if not include:
            continue
        key = tuple(p[0] for p in participants)
        payload = (tuple(p[1] for p in participants), counts)
        if key in pairs:
            if pairs[key] != payload:
                raise ValueError(
                    "Conflicting repeated pair in the same coverage definition. Review the original batch rows."
                )
            repeats["same_summary_within_selected_rows"] += 1
        pairs[key] = payload
        for sample, categories in participants:
            if sample in members and members[sample] != categories:
                raise ValueError(
                    "Inconsistent membership within one coverage definition."
                )
            members[sample] = categories
    return pairs, members, repeats


def compare(data, figure, manual, mode):
    pairs, members, duplicates = select_pairs(data, mode)
    panels = {}
    for panel, ref in figure.items():
        groups = ref["groups"]
        status = panel in {"a", "c"}
        idx = {k: i for i, (k, _) in enumerate(groups)}

        def group(category):
            return "|".join(category) if status else category[0]

        sizes = Counter(group(x) for x in members.values())
        positives = Counter()
        tabulated = Counter()
        outside = 0
        col = 0 if ref["threshold_cm"] == 8 else 1
        for (left, right), counts in pairs.values():
            a, b = group(left), group(right)
            if a not in idx or b not in idx:
                outside += 1
                continue
            key = tuple(sorted((idx[a], idx[b])))
            tabulated[key] += 1
            positives[key] += int(counts[col] > 0)
        cells = {}
        for key, cell in ref["figure_cells"].items():
            i, j = map(int, key.split(","))
            published = cell["optical_numerator"]
            if published is None:
                published = manual.get((panel, key))
            n = groups[i][1]
            m = groups[j][1]
            den = n * (n - 1) // 2 if i == j else n * m
            if den != cell["published_denominator_from_axis"]:
                raise ValueError("Figure denominator changed")
            a, b = sizes[groups[i][0]], sizes[groups[j][0]]
            workbook_den = a * (a - 1) // 2 if i == j else a * b
            cells[key] = dict(
                figure_numerator=published,
                figure_denominator=den,
                s12_positive_pairs=positives[i, j],
                s12_listed_pairs=tabulated[i, j],
                s12_enumerated_member_denominator=workbook_den,
                numerator_agrees=(
                    None if published is None else published == positives[i, j]
                ),
                denominator_agrees=den == workbook_den,
            )
        panels[panel] = {
            "cells": cells,
            "members_outside_axis_labels": sum(
                v for k, v in sizes.items() if k not in idx
            ),
            "pairs_outside_axis_labels": outside,
            "count_of_groups_matching_printed_size": sum(
                sizes[label] == size for label, size in groups
            ),
        }
    return dict(
        selection=mode,
        selected_pairs=len(pairs),
        selected_individuals=len(members),
        duplicate_diagnostics=dict(duplicates),
        panels=panels,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("workbook", "figure", "output"):
        p.add_argument(name, type=Path)
    p.add_argument(
        "--manual",
        type=Path,
        help="Optional independent transcriptions of unresolved cells: panel row column numerator/denominator, zero-based.",
    )
    args = p.parse_args()
    figure = json.loads(args.figure.read_bytes())
    if set(figure) != {"a", "b", "c", "d"}:
        raise ValueError("Expected the four printed panels.")
    manual = {}
    if args.manual:
        source_fraction_records = []
        for line in args.manual.read_text().splitlines():
            panel, i, j, value = line.split()
            key = i + "," + j
            x, n = map(int, value.split("/"))
            fc = figure[panel]["figure_cells"][key]
            if (
                (panel, key) in manual
                or fc["optical_numerator"] is not None
                or n != fc["published_denominator_from_axis"]
                or not 0 <= x <= n
            ):
                raise ValueError(
                    "Manual readback must cover only unresolved printed fractions."
                )
            manual[panel, key] = x
            source_fraction_records.append((panel, int(i), int(j), x, n))
        # Fingerprint the independently transcribed published figure before consulting S12.
        normalized = "".join(
            f"{p}\t{i}\t{j}\t{x}/{n}\n"
            for p, i, j, x, n in sorted(source_fraction_records)
        )
        if (
            sha256(normalized.encode()).hexdigest()
            != "713681487844f94697c9ab0cea7901d9b207d60bf397134c3056a4ceebcbf00d"
        ):
            raise ValueError(
                "The manual transcript differs from the published-figure-only readback. Reinspect the marked cells."
            )

    data, diagnostics = read_summary(args.workbook, figure["b"]["groups"])
    records = [
        compare(data, figure, manual, mode)
        for mode in ("table-high", "numeric-strict", "numeric-inclusive")
    ]
    with args.output.open("x") as f:
        json.dump(dict(workbook_checks=dict(diagnostics), results=records), f, indent=2)
    print(
        "Completed the independent workbook and figure comparison. The new results are in the supplied private output."
    )


if __name__ == "__main__":
    main()
