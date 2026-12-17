# SPDX-License-Identifier: GPL-3.0-or-later
"""Sensitivity to gene selection in P024 Supplementary Table 4, using Figure 5d rank order.

Use the original aggregate workbook and the article PDF. No participant input.
The reported estimate column is used as provided. Its units cannot be established
by this check. None of the filters below is asserted to be the unpublished code.
"""
import argparse
import csv
import hashlib
import json
import re
import runpy
import subprocess
import tempfile
import xml.etree.ElementTree as ET
import zipfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

TABLE_SHA = "1a20a7c82ca5491e65943e7191aa01e171a19726ea93673e49f9fd7df8613c29"


def effects(book, traits):
    if hashlib.sha256(book.read_bytes()).hexdigest() != TABLE_SHA:
        raise ValueError("Wrong Table 4 edition. Obtain the unchanged workbook from the supplement.")
    frames = []
    with zipfile.ZipFile(book) as z:
        workbook = ET.fromstring(z.read("xl/workbook.xml"))
        names = [s.attrib["name"] for s in workbook.findall(".//{*}sheet")]
        strings = ["".join(el.itertext()) for el in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        # This fast reader is specific to the pinned 10-column, shared-string sheets.
        for j, name in enumerate(names[:8], 1):
            if name not in traits:
                continue
            data = z.read(f"xl/worksheets/sheet{j}.xml")
            records = []
            for i, m in enumerate(re.finditer(rb"<row [^>]*>(.+?)</row>", data)):
                cells = re.findall(rb'<c r="([A-J])\d+"([^>]*)><v>([^<]*)</v></c>', m[1])
                assert b"".join(x[0] for x in cells) == b"ABCDEFGHIJ"
                row = [strings[int(v)] if b't="s"' in fmt else v.decode() for _, fmt, v in cells]
                if not i:
                    assert row[:4] == ["dx", "assay", "ID", "estimate"] and row[7:10:2] == ["FDR", "crossDis_cat"]
                else:
                    assert row[0] == name and row[9] in ("shared", "non-shared")
                    records.append((*row[:3], float(row[3]), float(row[7]), row[9]))
            assert data.count(b"<row ") == len(records) + 1
            frames.append(pd.DataFrame(records, columns=["dx", "assay", "ID", "estimate", "FDR", "category"]))
    return pd.concat(frames, ignore_index=True)


def profiles(data):
    records = []
    for name, assay in data.groupby("assay"):
        estimates = assay.pivot(index="ID", columns="dx", values="estimate")
        fdr = assay.pivot(index="ID", columns="dx", values="FDR")
        unshared = assay.pivot(index="ID", columns="dx", values="category").eq("non-shared")
        for a, b in combinations(estimates.columns, 2):
            values = estimates[[a,b]].dropna()
            passing = fdr[[a,b]].loc[values.index] < .05
            rules = {"all_common": np.ones(len(values), bool),
                     "nonshared": unshared.loc[values.index, [a,b]].all(axis=1),
                     "either": passing.any(axis=1), "both": passing.all(axis=1)}
            for rule, threshold in [("abs", values.abs() >= .5), ("pos", values >= .5)]:
                rules[rule+"any"] = (threshold & passing).any(axis=1)
                rules[rule+"all"] = (threshold & passing).all(axis=1)
            for rule, mask in rules.items():
                v = values.loc[mask]
                rho = spearmanr(v[a], v[b]).statistic if len(v) > 1 else np.nan
                records.append((name, a, b, rule, len(v), rho))
    return pd.DataFrame(records, columns=["assay", "trait1", "trait2", "rule", "n_genes", "rho"])


def verify(args, folder):
    extract = runpy.run_path(str(Path(__file__).with_name("figure5.py")))["extract"]
    d, _, _, _ = extract(args.pdf)
    traits = sorted(set(t for pair in d for t in pair))
    with (folder/"rg.tsv").open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["trait1", "trait2", "rg"])
        for pair, rg in d.items():
            writer.writerow([*pair, rg])
    table = effects(args.table4, traits)
    checks = {}
    for rule, rows in profiles(table).groupby("rule"):
        path = folder/(rule+".tsv")
        rows.to_csv(path, sep="\t", index=False, na_rep="NA")
        cmd = [args.java, "-jar", args.jar.resolve(), "ldsc-tools", "rg-expression", "--traits", ",".join(traits),
               "--correlations", "rg.tsv", "--expression", path, "--missing", "available", "--out", rule]
        subprocess.run(cmd, cwd=folder, check=True)
        summary = pd.read_table(folder/rule/"concordance.tsv")
        values = rows.groupby(["trait1","trait2"]).rho
        metrics = {"observed": int(rows.rho.notna().sum()), "expected": 405}
        for stat in ["mean", "median"]:
            y = getattr(values, stat)().reindex(list(d))
            score = summary.loc[summary.scope == stat, "spearman_rho"].item()
            if y.isna().any():
                assert np.isnan(score)
                metrics[stat] = None
            else:
                expected = spearmanr(list(d.values()), y).statistic
                assert abs(expected - score) < 1e-12
                metrics[stat] = score
        checks[rule] = metrics
    return dict(table_sha256=TABLE_SHA, selected_rows=len(table), selected_traits=traits,
                jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(), profiles=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--pdf", required=True, type=Path)
    parser.add_argument("--table4", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        result = verify(args, Path(tmp))
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)


if __name__ == "__main__":
    main()
