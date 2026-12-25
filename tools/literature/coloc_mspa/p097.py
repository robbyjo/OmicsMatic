# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent P097 workbook checks for coloc replication and peptide weights."""

import csv
from collections import Counter
from hashlib import sha256
from math import isclose
from pathlib import Path

from openpyxl import load_workbook
from openpyxl.utils import column_index_from_string


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sheet(book, name, columns):
    indices = [column_index_from_string(c) - 1 for c in columns.split()]
    for n, row in enumerate(book[name].iter_rows(min_row=4, values_only=True), 4):
        if row[0] not in (None, ""):
            yield n, tuple(row[i] for i in indices)


def table(out, name, columns):
    key, *fields = columns.split()
    data = {}
    with (out / name).open(encoding="utf-8", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        header = reader.fieldnames or []
        require(len(set(header)) == len(header) and set(columns.split()) <= set(header),
                f"{name} has missing or duplicate columns")
        for row in reader:
            require(None not in row and None not in row.values() and row[key] not in data,
                    f"{name} malformed or duplicate row {reader.line_num}")
            data[row[key]] = tuple(row[k] for k in fields)
    return data


def replication(book, out):
    actual = table(out, "replication.tsv", "st2_row winner joint_p h4_pass same_direction status")
    counts = Counter()
    for n, (winner, tarkin, aligned, p, cd, ce) in sheet(book, "ST2", "AV BE BM CC CD CE"):
        label = f"ST2 row {n}"
        require(str(n) in actual, f"Missing {label}")
        w, joint, passed, same, status = actual.pop(str(n))
        require(w == winner, f"{label} hypothesis")
        if p == ".":
            require(cd == ce == aligned == "." and (joint, passed, same, status) ==
                    (".", "NA", "NA", "UNAVAILABLE"), f"{label} unavailable result")
        else:
            h4 = winner == "H4" and p * 1980 < 5e-8
            concordant = tarkin * aligned > 0
            expected = "REPLICATED" if h4 and concordant else "NOT_REPLICATED"
            require((int(cd), int(ce)) == (h4, concordant), f"{label} worksheet flags")
            require(float(joint) == p and (passed, same, status) ==
                    (str(h4).lower(), str(concordant).lower(), expected), f"{label} result")
        counts[status] += 1
    require(not actual and sum(counts.values()) == 364, "ST2 row coverage")
    return dict(counts)


def check(book: Path, out: Path):
    require(sha256(book.read_bytes()).hexdigest() ==
            "7214c9fb3b735de3962b65cafa27668ada0461ed1475c2856f3b58ab939775c8",
            "Expected original P097 Supplementary Tables workbook")
    wb = load_workbook(book, read_only=True, data_only=True)
    try:
        rep = replication(wb, out)
        peptides = {}
        for n, (protein, variant, *vectors) in sheet(wb, "ST8", "I B BJ BN BO BP"):
            require((protein, variant) not in peptides, f"Ambiguous ST8 row {n}")
            peptides[protein, variant] = n, vectors
        published = table(out, "published.tsv", "st10_row st8_row protein variant status eligible "
                          "detections support_detections mspa reported_mspa reported_h3 reported_h4 reported_either")
        weights = table(out, "weights.tsv", "comparison group detections")
        counts = Counter()
        for n, (protein, target, variant, mspa, k, either, h4, h3) in sheet(wb, "ST10", "B C E AM BF BG BH BI"):
            label = f"ST10 row {n}"
            require((protein, variant) in peptides and str(n) in published, f"Unmatched {label}")
            st8, vectors = peptides[protein, variant]
            row = published.pop(str(n))
            require(row[:3] == (str(st8), protein, variant), f"{label} protein/variant join")
            counts["rows"] += 1
            if mspa == "NA":
                # GNAS has an Excel time in BJ. No eligible intervals exist for either missing pQTL.
                require(k == either == h4 == h3 == "NA" and
                        all(set(str(v).split(":")) == {"NA"} for v in vectors[1:]) and
                        row[3:] == ("UNAVAILABLE",) + ("NA",) * 8, f"{label} missing results")
                counts["unavailable"] += 1
                continue
            tokens = [str(v).split(":") for v in vectors]
            require(len(set(map(len, tokens))) == 1, f"ST8 row {st8} vector lengths")
            eligible = total = support = 0
            for pos, (size, lower, upper, flag) in enumerate(zip(*tokens), 1):
                group = f"q{n}"
                comparison = f"{group}_p{pos}"
                if lower == upper == "NA":
                    require(flag == "NA", f"{comparison} missing interval")
                    counts["missing_intervals"] += 1
                    continue
                exclude_zero = float(lower) > 0 or float(upper) < 0
                require(float(lower) <= float(upper) and flag == ("*" if exclude_zero else "-"),
                        f"{comparison} confidence interval vs BP")
                require(weights.pop(comparison, None) == (group, size), f"{comparison} weight")
                eligible += 1
                total += int(size)
                if exclude_zero:
                    support += int(size)
            require(eligible == k and total > 0 and row[3:7] ==
                    ("OK", str(eligible), str(total), str(support)), f"{label} detection counts")
            expected = (support / total, mspa, h3, h4, either)
            require(abs(expected[0] - mspa) < 2e-15 and abs(h3 + h4 - either) < 2e-15 and
                    all(isclose(float(x), y, rel_tol=0, abs_tol=2e-15) for x, y in zip(row[7:], expected)),
                    f"{label} MSPA or reported fractions")
            counts["eligible"] += eligible
            if mspa < 0.2:
                counts["low_mspa"] += 1
                counts["low_mspa_low_either"] += either < 0.2
                counts["low_mspa_high_h4"] += h4 > 0.8
                counts["low_mspa_high_h3"] += h3 > 0.8
                require(h3 <= 0.8 or target == "ITGA2", f"{label} unexpected H3 outlier")
        require(not published and not weights and counts["rows"] == 392, "ST10 or weight coverage")
        return {"replication": rep, "published": dict(counts)}
    finally:
        wb.close()
