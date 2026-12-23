#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit the published P032 pathfindR tables and derive candidate inputs, offline.

The archived script cannot recover the original run. We match complete condition
labels from S12 to the corresponding S6 rows, preserving their original order,
identifiers and Excel numeric text. This is an explicit alternative interpretation.
"""
import argparse
from collections import Counter, defaultdict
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
TABLES = ("data_tables.zip", "dc9e2efb04d24f1a6d4b8db6a8b1d5cd01c935777c3740088be339de5b5062b4")
SCRIPTS = ("Statistical_analyses.zip", "76920639f2941c920ef1ed46c7fc2924dd1e4bfe0955b08e66bda24ee1fc9d78")
S6 = ("data_tables/S6_bulk_RNASeq_Mediator_DESeq2_output_significant_differentially_expressed_genes.xlsx",
      "d7d0446866f603560de0f6e970cfcd65b18e0b92bdaea1bb1101d614c062ed81")
S12 = ("data_tables/S12_MED12_KO_pathfindR_all_genes.xlsx",
       "0622eed32b067e2cbf21d6d405fdbf66a21790ac82c3b61cfc6ca3143ab59c39")
SCRIPT = ("Statistical_analyses/06_PathfindR_analysis_bulk_RNAseq.R",
          "3e5d78206d830372432cee0cb3d1f862f61008235d9a2cf18009250d03cc77cb")
S6_HEADER = "gene_id baseMean log2FoldChange lfcSE stat pvalue padj KO cell_type stimulation gene_name".split()
S12_HEADER = ("ID Term_Description Fold_Enrichment occurrence support lowest_p highest_p "
              "Up_regulated Down_regulated condition").split()
CONDITIONS = ("MED12_Teff_Resting", "MED12_Teff_Stimulated", "MED12_Treg_Resting", "MED12_Treg_Stimulated")


def require(test, message):
    if not test:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def checked(data, pin):
    name, expected = pin
    require(digest(data) == expected, f"Restore the pinned {name} from Zenodo record 13924126")
    return {"name": name, "sha256": expected, "bytes": len(data)}


def members(path, pin, wanted):
    data = path.read_bytes()
    meta = checked(data, pin)
    meta["url"] = BASE + pin[0] + "/content"
    result = []
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for key in wanted:
            raw = archive.read(key[0])
            result.append((raw, checked(raw, key)))
    return meta, result


def sheet(raw, meta, header):
    """The two pinned workbooks each contain one sheet and fewer than 26 columns."""
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(len(sheets) == 1, "Expected exactly one sheet")
        meta["sheet"] = sheets[0].get("name")
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            strings = ["".join(s.itertext()) for s in
                       ET.fromstring(book.read("xl/sharedStrings.xml")).findall("{*}si")]
        rows = []
        blanks = 0
        with book.open("xl/worksheets/sheet1.xml") as xml:
            for _, row in ET.iterparse(xml, events=("end",)):
                if not row.tag.endswith("}row"):
                    continue
                values = [""] * len(header)
                for c in row.findall("{*}c"):
                    text = c.findtext("{*}v") or ""
                    if c.get("t") == "inlineStr":
                        text = "".join(c.itertext())
                    if not text:
                        continue
                    if c.get("t") == "s":
                        text = strings[int(text)]
                    col = re.fullmatch(r"([A-Z])\d+", c.get("r"))
                    require(col and ord(col[1]) - 65 < len(header), "Unexpected nonempty column")
                    values[ord(col[1]) - 65] = text
                row.clear()
                if not any(values):
                    blanks += 1
                    continue
                require(not blanks, "Found an internal blank row")
                rows.append(values)
        require(rows and rows[0] == header, "Unexpected worksheet header")
        meta.update(rows=len(rows) - 1, blank_tail=blanks, physical_rows=len(rows) + blanks)
        return [dict(zip(header, values)) for values in rows[1:]]


def script_audit(raw, meta):
    code = raw.decode("utf-8")
    sizes = [int(x) for x in re.findall(r"min_gset_size\s*=\s*(\d+)", code)]
    thresholds = [float(x) for x in re.findall(r"(?:p_val|enrichment)_threshold\s*=\s*([\d.]+)", code)]
    require(sizes == [5, 10] and thresholds == [0.05] * 4, "Review script thresholds")
    require(code.count('gene_sets = c("KEGG", "Reactome", "GO-BP")') == 2, "Review the gene sets")
    require('KO_list <- "MED12"' in code and 'filter(condition == ko)' in code, "Review the condition filter")
    meta.update(trial_min_gset_size=sizes[0], loop_min_gset_size=sizes[1],
                p_val_threshold=thresholds[0], enrichment_threshold=thresholds[0],
                requested_gene_sets=["KEGG", "Reactome", "GO-BP"], loop_label="MED12",
                qualification="The first call is a single-condition trial. The final loop is labelled as S12.")
    return meta


def comparison(records, terms):
    values = {r["gene_name"]: float(r["log2FoldChange"]) for r in records}
    require(len(values) == len(records) and "" not in values, "Ambiguous gene symbols in a candidate group")
    require(all(math.isfinite(v) for v in values.values()), "Nonfinite fold change")
    lines = ["Gene.symbol\tlogFC\tadj.P.Val"]
    for r in records:
        symbol = r["gene_name"]
        require(not re.search(r"[\r\n\t]", symbol), "Unsupported gene symbol")
        lines.append("\t".join([symbol, r["log2FoldChange"], r["padj"]]))
    tsv = ("\n".join(lines) + "\n").encode("utf-8")
    ordered = [float(t["lowest_p"]) for t in terms]
    info = {"rows": len(records), "sha256": digest(tsv), "published_terms": len(terms),
            "ascending_lowest_p": ordered == sorted(ordered), "lowest_p": min(ordered)}
    for key, sign in (("Up_regulated", 1), ("Down_regulated", -1)):
        symbols = {gene for t in terms for gene in t[key].split(", ") if gene}
        info[key] = {"unique_symbols": len(symbols), "absent_from_s6": sorted(symbols - values.keys()),
                     "direction_conflicts": sorted(g for g in symbols & values.keys() if sign * values[g] <= 0)}
    return tsv, info


def audit(tables, scripts):
    source, [(code, script)] = members(scripts, SCRIPTS, [SCRIPT])
    script_audit(code, script)
    data, [(counts, s6), (results, s12)] = members(tables, TABLES, [S6, S12])
    observed = sheet(counts, s6, S6_HEADER)
    published = sheet(results, s12, S12_HEADER)
    by_condition = defaultdict(list)
    for row in observed:
        p = float(row["padj"])
        require(0 <= p <= 1, "Invalid S6 adjusted P")
        if p < 0.05:
            condition = "_".join(row[key] for key in ("KO", "cell_type", "stimulation"))
            by_condition[condition].append(row)
    s6["padj_lt_005"] = sum(map(len, by_condition.values()))
    s6["composite_labels"] = {k: len(v) for k, v in sorted(by_condition.items())}
    script["literal_loop_rows"] = len(by_condition.get(script["loop_label"], []))
    reported = defaultdict(list)
    for row in published:
        require(re.fullmatch(r"hsa[0-9]{5}", row["ID"]), "Unexpected S12 identifier")
        require(0 <= float(row["lowest_p"]) <= float(row["highest_p"]) <= 0.05, "Invalid S12 P range")
        reported[row["condition"]].append(row)
    require(set(reported) == set(CONDITIONS) <= by_condition.keys(), "Cannot resolve the S12 condition labels")
    require(len({(r["condition"], r["ID"]) for r in published}) == len(published), "Repeated S12 ID in a condition")
    s12.update(unique_terms=len({r["ID"] for r in published}), kegg_ids=len(published),
               occurrence_counts=dict(sorted(Counter(r["occurrence"] for r in published).items())),
               minimum_lowest_p=min(float(r["lowest_p"]) for r in published),
               maximum_highest_p=max(float(r["highest_p"]) for r in published))
    outputs = {}
    conditions = {}
    for name in CONDITIONS:
        filename = name + ".tsv"
        outputs[filename], conditions[name] = comparison(by_condition[name], reported[name])
        conditions[name]["file"] = filename
    warnings = [
        "The trial requires the missing subunit_specific object and later references output_df_aire.",
        "The archived loop filters composite labels against MED12 alone and matches no S6 rows. "
        "It also includes a trailing comma in the call and suppresses errors.",
        "The trial and loop use different minimum gene set sizes. Neither establishes the settings used for S12.",
        "All published term IDs are KEGG-style. S12 cannot verify Reactome or GO-BP calculations.",
        "Candidate inputs match the complete S12 labels to S6 after filtering. Keep this interpretation separate "
        "from literal script execution. Review unmatched symbols before comparing results. No aliases were assigned."
    ]
    report = dict(paper_id="P032", doi="10.1038/s41586-024-08314-y", software="pathfindR 1.6.4",
                  original_run_reproduced=False, archives={"tables": data, "scripts": source},
                  script=script, s6=s6, s12=s12, conditions=conditions, warnings=warnings)
    return outputs, report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", required=True, type=Path, help="Zenodo 13924126 data_tables.zip")
    parser.add_argument("--scripts", required=True, type=Path, help="Zenodo 13924126 Statistical_analyses.zip")
    parser.add_argument("--out", required=True, type=Path, help="New private directory")
    args = parser.parse_args()
    try:
        if args.out.exists():
            raise ValueError("Choose a new output directory")
        for path, pin in [(args.tables, TABLES), (args.scripts, SCRIPTS)]:
            if not path.is_file():
                print(f"SKIP3. Restore {pin[0]} from Zenodo 13924126 at {path}.", file=sys.stderr)
                return 3
        outputs, report = audit(args.tables, args.scripts)
        outputs["study.json"] = (json.dumps(report, indent=2, allow_nan=False) + "\n").encode("utf-8")
        args.out.mkdir(mode=0o700, parents=True)
        for name, data in outputs.items():
            with (args.out / name).open("xb") as out:
                out.write(data)
        for warning in report["warnings"]:
            print("WARNING. " + warning, file=sys.stderr)
        print(f"Wrote {len(report['conditions'])} candidate input tables and study.json to {args.out}")
        return 0
    except (ValueError, OSError, KeyError, IndexError, ET.ParseError, zipfile.BadZipFile) as exc:
        print(f"FAIL2. {exc}. Check the archives and output path. Discard partial files and retry in a new directory.",
              file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
