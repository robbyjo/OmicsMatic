"""Project P134 Supplementary Tables 2 and 10 and compare independent analytic ranks with Figure 2g."""
import argparse
from collections import defaultdict
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
from statistics import NormalDist
import xml.etree.ElementTree as ET
from zipfile import ZipFile

WORKBOOK_SHA = "ec05e24e2b5f9c384cb7b806f78607bd662bd93940d98b10fb8c1aef0a95d4ec"
# Nature Genetics 58, p. 2230, Fig. 2g. Values as printed.
FIGURE = {"GLS_Mminus": (4.38, 1.2e-5), "GLS_Mplus": (4.19, 2.8e-5),
          "MOS_Mminus": (-4.94, 7.9e-7), "MOS_Mplus": (-4.72, 2.4e-6),
          "PLS_Mminus": (-1.92, .055), "PLS_Mplus": (2.45, .014)}
STATES = ["MOS_Mminus", "GLS_Mminus", "GLS_Mplus", "PLS_Mminus", "MOS_Mplus", "PLS_Mplus"]


def checksum(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_sheet(book, sheet, strings):
    root = ET.fromstring(book.read(f"xl/worksheets/sheet{sheet}.xml"))
    for row in root.findall(".//{*}row"):
        data = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is not None:
                data[cell.get("r").rstrip("0123456789")] = strings[int(value)] if cell.get("t") == "s" else value
        yield int(row.get("r")), data


def sheet_data(book, strings, sheet, columns):
    result = {}
    for index, row in read_sheet(book, sheet, strings):
        if index < 4 or "A" not in row:
            continue
        name = row["A"]
        if not name or name in result:
            raise ValueError("Unexpected empty or repeated regulator: " + str(name))
        values = [float(row[col]) for col in columns]
        if not all(math.isfinite(v) for v in values):
            raise ValueError("Missing or nonfinite published activity")
        result[name] = values
    return result


def normal_ranks(values):
    """Tie-averaged quantile transform of the entire activity profile."""
    score = {}
    index = 1
    for _, group in itertools.groupby(sorted(values, key=values.get), key=values.get):
        names = list(group)
        rank = index + (len(names) - 1) / 2
        z = NormalDist().inv_cdf(rank / (len(values) + 1))
        for name in names:
            score[name] = z
        index += len(names)
    return score


def prepare(workbook, out):
    if checksum(workbook) != WORKBOOK_SHA:
        raise ValueError("Unexpected study workbook")
    out.mkdir()
    with ZipFile(workbook) as book:
        strings = ["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        state = sheet_data(book, strings, 3, "BCDEFG")
        bulk = {k: v[0] for k, v in sheet_data(book, strings, 11, "B").items()}
        header = dict(read_sheet(book, 3, strings))[3]
        if [header[k] for k in "BCDEFG"] != ["MOS (M-)", "GLS (M-)", "GLS (M+)", "PLS (M-)", "MOS (M+)", "PLS (M+)"]:
            raise ValueError("The published state ordering changed")
    if len(state) != 1788 or len(bulk) != 1835:
        raise ValueError("Published protein counts changed")
    with (out/"bulk.tsv").open("x") as f:
        f.write("gene\tGLS_minus_MOS\n")
        for name, nes in bulk.items():
            f.write(f"{name}\t{nes:.17g}\n")
    scores = normal_ranks(bulk)
    result = {}
    with (out/"state-regulons.tsv").open("x") as f:
        f.write("network\tregulator\ttarget\ttfmode\tlikelihood\n")
        for column, label in enumerate(STATES):
            ordered = sorted(state, key=lambda gene: (state[gene][column], gene))
            for count in (25, 50, 100):
                low, high = ordered[:count], ordered[-count:]
                tied = (state[ordered[count-1]][column] == state[ordered[count]][column] or
                        state[ordered[-count-1]][column] == state[ordered[-count]][column])
                for weighted in (False, True):
                    method = "absolute_NES" if weighted else "equal"
                    name = f"{label}_{count}_{method}"
                    contributions = []
                    weights = []
                    unknown = []
                    for sign, selection in ((-1, low), (1, high)):
                        for gene in selection:
                            w = abs(state[gene][column]) if weighted else 1.0
                            f.write(f"Elyada\t{name}\t{gene}\t{sign}\t{w:.17g}\n")
                            if gene in scores:
                                contributions.append(sign*w*scores[gene])
                                weights.append(w)
                            else:
                                unknown.append(gene)
                    es = sum(contributions)/sum(weights)
                    # VIPER aREA's NES uses sum of the squared likelihoods normalized by maximum.
                    nes = es * math.sqrt(sum((w/max(weights))**2 for w in weights))
                    fig, p = FIGURE[label]
                    result[name] = dict(state=label, targets_per_tail=count, weighting=method,
                                        targets_with_scores=len(weights), missing_targets=unknown,
                                        boundary_tie=tied, independent_es=es, independent_nes=nes,
                                        two_sided_normal_p=math.erfc(abs(nes)/math.sqrt(2)),
                                        published_nes=fig, published_p=p, delta_from_figure=nes-fig)
    return dict(st2_regulators=len(state), st10_regulators=len(bulk), overlap=len(state.keys() & bulk.keys()),
                workbook_sha256=WORKBOOK_SHA, figure_page=2230, paper_figure="2g",
                reported_methods={"results":"two-sided aREA","figure_caption":"two-sided GSEA with 1,000 permutations"},
                bulk_sha256=checksum(out/"bulk.tsv"), regulon_sha256=checksum(out/"state-regulons.tsv"),
                profiles=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("workbook", type=Path)
    p.add_argument("out", type=Path)
    args = p.parse_args()
    result = prepare(args.workbook, args.out)
    with (args.out/"figure-inputs.json").open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
