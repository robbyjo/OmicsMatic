#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit P032's S18 GSEA summaries and extract the script 02 label fixture offline.

This checks a single pinned study release, without running any archived code.
No original ranked list or complete term membership is synthesized.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
import zipfile

BASE = "https://zenodo.org/api/records/13924126/files/"
TABLES = ("data_tables.zip", 57967623, "dc9e2efb04d24f1a6d4b8db6a8b1d5cd01c935777c3740088be339de5b5062b4")
SCRIPTS = ("Statistical_analyses.zip", 32489, "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78")
S18 = ("data_tables/S18_GSEA_output_clusterprofiler_MED12_KO.xlsx", 194770,
       "a82c6d0462e6becae90b62ef8d37484de24a6d81361e39ca7d947b493eadb802")
SCRIPT02 = ("Statistical_analyses/02_DESeq2_H3K27ac_CUTnRUN_KOs_5000bp.R", 24708,
            "bad97e46cc202c6ad0ebce7f217b0176d483cc651b2a8edbbda7191db33382d5")
SCRIPT10 = ("Statistical_analyses/10_GSEA_analysis_MED12_KO.R", 2354,
            "6e43f327290353b2f9357ece08b3ced83062269c72ae57d02351811ee2cd588f")
HEADER = ("ID Description setSize enrichmentScore NES pvalue p.adjust qvalue rank "
          "leading_edge core_enrichment condition").split()
TARGET = "MYC_UP.V1_UP"
UNFILTERED = "20230119_DESeq2_output_independent_comparisons.csv"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def checked(data, pin):
    name, size, expected = pin
    require(len(data) == size and hashlib.sha256(data).hexdigest() == expected,
            f"Restore the pinned {name} from Zenodo 13924126")
    return {"name": name, "bytes": size, "sha256": expected}


def members(path, pin, wanted):
    require(path.stat().st_size == pin[1], f"Wrong size for {pin[0]}")
    data = path.read_bytes()
    meta = checked(data, pin)
    meta["url"] = BASE + pin[0] + "/content"
    files = []
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        require(not any(k.split("/")[-1] == UNFILTERED for k in archive.namelist()),
                "Review the newly available ranking source")
        for key in wanted:
            raw = archive.read(key[0])
            files.append((raw, checked(raw, key)))
    return meta, files


def labels(raw, meta):
    code = raw.decode("utf-8-sig").splitlines()
    require(code[1].strip() == "library(stringr)" and code[135].strip() == "for(ko in koL_tf){"
            and code[144].strip() == 'KO <- str_extract(ko, "[^-]+")', "Review script 02 label extraction")
    match = re.fullmatch(r"koL_tf = c\((.+)\)", code[35].strip())
    require(match, "Review script 02 koL_tf")
    names = json.loads("[" + match[1] + "]")
    require(len(names) == 6 and len(set(names)) == 6 and
            all(re.fullmatch(r"[A-Z0-9]+-[0-9]+", s) for s in names), "Unexpected script 02 labels")
    tsv = ("label\n" + "\n".join(names) + "\n").encode("utf-8")
    meta.update(lines=[2, 36, 136, 145], variable="koL_tf", function="stringr::str_extract",
                pattern="[^-]+", input_count=len(names), output="labels.tsv",
                labels_sha256=hashlib.sha256(tsv).hexdigest())
    return tsv


def plot_calls(raw, meta):
    code = raw.decode("utf-8-sig").splitlines()
    require(code[2] == "library(enrichplot)" and UNFILTERED in code[12]
            and "msigdbr" in code[35] and "select(gs_name, gene_symbol)" in code[36],
            "Review script 10 ranking source and annotation")
    for i, group in enumerate(("rest", "stim")):
        require(f"{group}_gene_list <- MED12_{group}_genes$log2FoldChange" in code[19+i]
                and f"names({group}_gene_list) <- MED12_{group}_genes$gene_name" in code[23+i]
                and f"na.omit({group}_gene_list)" in code[27+i]
                and f"sort({group}_gene_list_filter, decreasing = TRUE)" in code[31+i]
                and f"{group}_gsea_mssig <- GSEA({group}_gene_list_filter, TERM2GENE = m_df_gene_name)" in code[39+i],
                "Review script 10 ranking and GSEA inputs")
        expected = f'gseaplot({group}_gsea_mssig, by = "all", title = "{TARGET}", geneSetID = "{TARGET}")'
        require(code[44+i].strip() == expected, "Review script 10 plotting calls")
    meta.update(lines=[3, 13, 20, 21, 24, 25, 28, 29, 32, 33, 36, 37, 40, 41, 45, 46],
                function="enrichplot::gseaplot", by="all", geneSetID=TARGET, title=TARGET,
                unfiltered_source=UNFILTERED, unfiltered_source_in_supplied_archives=False,
                ranking="Nonmissing log2FoldChange named by gene_name, sorted descending within each condition.",
                membership="All human msigdbr 7.5.1 gs_name and gene_symbol pairs per paper Methods and script 10.")


def worksheet(raw, meta):
    """Decode the verified XLSX layout, retaining Excel row numbers and cell text."""
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(len(sheets) == 1 and sheets[0].get("sheetId") == "1", "Unexpected S18 sheets")
        meta["sheet"] = sheets[0].get("name")
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
        rows = ET.fromstring(book.read("xl/worksheets/sheet1.xml")).findall(".//{*}row")
    require(len(rows) == 574, "Unexpected S18 row count")
    for number, row in enumerate(rows, 1):
        cells = row.findall("{*}c")
        require([c.get("r") for c in cells] == [f"{col}{number}" for col in "ABCDEFGHIJKL"],
                f"Unexpected S18 columns at row {number}")
        values = []
        for cell in cells:
            text = cell.findtext("{*}v")
            require(text and cell.get("t") in (None, "s"), f"Invalid S18 cell at row {number}")
            values.append(strings[int(text)] if cell.get("t") == "s" else text)
        if number == 1:
            require(values == HEADER, "Unexpected S18 header")
        else:
            yield number, dict(zip(HEADER, values))


def summary(raw, meta):
    totals = {name: {"rows": 0, "positive_ES": 0, "negative_ES": 0, "repeated_core_tokens_rows": 0}
              for name in ("Resting", "Stimulated")}
    targets, seen = {}, set()
    for number, row in worksheet(raw, meta):
        term, group = row["ID"], row["condition"]
        key = (group, term)
        require(group in totals and term and term == row["Description"] and key not in seen,
                f"Invalid S18 identity at row {number}")
        seen.add(key)
        size, rank = int(row["setSize"]), int(row["rank"])
        es, nes, p, adj, q = (float(row[k]) for k in HEADER[3:8])
        require(10 <= size <= 500 and rank > 0 and 0 < abs(es) <= 1 and math.isfinite(nes)
                and es * nes > 0 and 0 <= p <= adj <= 1 and 0 <= q <= 1,
                f"Invalid S18 statistics at row {number}")
        core = row["core_enrichment"].split("/")
        require(all(core) and len(core) <= size and re.fullmatch(r"tags=\d+%, list=\d+%, signal=\d+%", row["leading_edge"]),
                f"Invalid S18 leading edge at row {number}")
        counts = totals[group]
        counts["rows"] += 1
        counts["positive_ES" if es > 0 else "negative_ES"] += 1
        counts["repeated_core_tokens_rows"] += int(len(core) != len(set(core)))
        if term == TARGET:
            targets[group] = {"excel_row": number, "ID": term, "setSize": size, "enrichmentScore": es, "NES": nes,
                              "pvalue": p, "p.adjust": adj, "qvalue": q, "rank": rank, "leading_edge": row["leading_edge"],
                              "core_token_count": len(core), "distinct_core_tokens": len(set(core)), "marker_rank": None}
    require(len(seen) == 573 and len({term for _, term in seen}) == 525
            and totals["Resting"]["rows"] == 376 and totals["Stimulated"]["rows"] == 197
            and sum(c["repeated_core_tokens_rows"] for c in totals.values()) == 11,
            "Unexpected S18 coverage")
    for group, expected in (("Resting", (44, 159, -0.51698069948254999, 3485, 92)),
                            ("Stimulated", (442, 161, -0.46899283096392802, 9327, 104))):
        keys = ("excel_row", "setSize", "enrichmentScore", "rank", "distinct_core_tokens")
        require(group in targets and tuple(targets[group][k] for k in keys) == expected, f"Review {group} target")
    meta.update(rows=len(seen), unique_terms=len({term for _, term in seen}), by_condition=totals)
    return targets


def audit(tables, scripts):
    source, [(raw02, m02), (raw10, m10)] = members(scripts, SCRIPTS, [SCRIPT02, SCRIPT10])
    data, [(raw18, m18)] = members(tables, TABLES, [S18])
    tsv = labels(raw02, m02)
    plot_calls(raw10, m10)
    targets = summary(raw18, m18)
    warnings = [
        "S18 contains reported statistics. The two original GSEA plots remain unverified.",
        "Recover the full unfiltered ranked input and the human msigdbr 7.5.1 memberships or saved GSEA objects. Do not use the significant-only S6 table.",
        "S18 core_enrichment contains leading-edge tokens only. Eleven rows contain repeated tokens. These lists cannot recover complete memberships.",
        "S18 rank is a result statistic. Compute the plot marker as the first position closest to the reported ES on the complete running curve.",
        "Script 02 labels are a separate string extraction fixture. They are unrelated to the plotted ranking."
    ]
    report = {"paper_id": "P032", "doi": "10.1038/s41586-024-08314-y", "original_run_reproduced": False,
              "archives": {"tables": data, "scripts": source}, "script02": m02, "script10": m10,
              "s18": m18, "targets": targets, "warnings": warnings}
    return report, tsv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", required=True, type=Path, help=TABLES[0])
    parser.add_argument("--scripts", required=True, type=Path, help=SCRIPTS[0])
    parser.add_argument("--out", required=True, type=Path, help="New output directory")
    args = parser.parse_args()
    try:
        require(not args.out.exists(), "Choose a new output directory")
        for path, pin in ((args.tables, TABLES), (args.scripts, SCRIPTS)):
            if not path.is_file():
                print(f"SKIP3. Restore {pin[0]} from Zenodo 13924126 at {path}.", file=sys.stderr)
                return 3
        report, tsv = audit(args.tables, args.scripts)
        encoded = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf-8")
        args.out.mkdir(mode=0o700, parents=True)
        scores = "ID\tcondition\tsetSize\tenrichmentScore\n" + "".join(
            f"{entry['ID']}\t{group}\t{entry['setSize']}\t{entry['enrichmentScore']:.17g}\n"
            for group, entry in report["targets"].items())
        for name, data in (("labels.tsv", tsv), ("study.json", encoded), ("reported.tsv", scores.encode("utf-8"))):
            with (args.out / name).open("xb") as stream:
                stream.write(data)
        for warning in report["warnings"]:
            print("WARNING. " + warning, file=sys.stderr)
        print("Checked 573 S18 results and wrote study.json, two scores in reported.tsv and six labels in labels.tsv.")
        return 0
    except (ValueError, OSError, KeyError, IndexError, ET.ParseError, zipfile.BadZipFile) as exc:
        print(f"FAIL2. {exc}. Verify both source archives and retry in a new directory. Discard partial outputs.", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
