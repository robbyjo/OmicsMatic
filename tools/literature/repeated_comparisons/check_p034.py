#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Figure 4c and Extended Data Figure 4a using the public P034 workbook."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import shutil
import statistics
import subprocess
import urllib.request

import openpyxl

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11779642.1/41586_2024_8305_MOESM4_ESM.xlsx"
DIGEST = "5dfa44be0d8f7cbc14c8d9774011df09c522344a8b8d79fc89ca460ebde89879"
VISITS = ["C1D1", "C1D2", "C2D1", "C3D1"]
# Workbook rows contain visits in four adjacent columns, without participant IDs.
# Each marker is read independently. Never link participants across worksheets.
PANELS = [
    ("Fig. 4c-e", "CXCL-9", 68, 11, 79, ["0.0008", "<0.0001", "<0.0001"]),
    ("Ext. fig. 4", "CXCL-10", 64, 10, 75, ["<0.0001", "<0.0001", "0.0002"]),
]


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def table(file):
    with file.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(file, header, rows):
    with file.open("x", encoding="utf8", newline="") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def check_panel(wb, folder, spec, java, jar):
    sheet, marker, n1, n2, reported_n, printed = spec
    data = list(wb[sheet].values)
    header, rows = data[0], data[1:]
    require(header[0] == marker+" [pg/mL]" and [v.strip() for v in header[1:]] == VISITS, "Check visit headers")
    require([(i, "".join(r[0].split())) for i, r in enumerate(rows) if r[0]] ==
            [(0, f"PD/SD[n={n1}]"), (n1, f"PR/CR[n={n2}]")], "Unexpected strata or counts")
    values = [row[1:] for row in rows]
    require(len(rows) == n1+n2 and all(len(v) == 4 and all(type(x) in (int,float) and math.isfinite(x)
            for x in v) for v in values), "Check worksheet dimensions or missing visits")
    write(folder/(marker+".tsv"), ["subject","B","value"],
          ((i, name, value) for i, row in enumerate(values, 1) for name, value in zip(VISITS, row)))
    subprocess.run([java, "-jar", jar, "factorial", "repeated", "--design", "one-way",
                    "--input", marker+".tsv", "--correction", "gg", "--compare", "B",
                    "--control", VISITS[0], "--adjust", "dunnett", "--out", marker,
                    "--no-log", "--no-config"], cwd=folder, check=True)
    actual = folder/marker
    require(json.loads((actual/"analysis-status.json").read_text())["exit_code"] == 0, "Incomplete fit")
    omnibus, = table(actual/"anova.tsv")
    pairs = table(actual/"pairs.tsv")
    require([p["first"] for p in pairs] == VISITS[1:], "Wrong contrast order")
    require(omnibus["term"] == "B" and int(omnibus["error_df"]) == 3*(len(rows)-1), "Wrong block model")
    result = []
    for i, (pair, expected) in enumerate(zip(pairs, printed), 1):
        delta = [row[i]-row[0] for row in values]
        estimate = statistics.mean(delta)
        se = statistics.stdev(delta)/math.sqrt(len(delta))
        t = estimate/se
        for key, val in [("estimate", estimate), ("se", se), ("t", t), ("df", len(delta)-1)]:
            require(math.isclose(float(pair[key]), val, rel_tol=2e-12), "Mismatch in "+key)
        require(pair["second"] == VISITS[0] and pair["method"] == "paired"
                and int(pair["family_size"]) == 3, "Wrong calibration")
        p = float(pair["adjusted"])
        match = p < .0001 if expected.startswith("<") else f"{p:.4f}" == expected
        result.append(dict(visit=pair["first"], estimate=estimate, se=se, t=t, df=len(delta)-1,
                           p=float(pair["p"]), adjusted=p, printed=expected, agrees_at_printed_precision=match,
                           lower=float(pair["lower"]), upper=float(pair["upper"])))
    return dict(marker=marker, sheet=sheet, visits=VISITS, n=len(rows), reported_n=reported_n,
                same_denominator=reported_n == len(rows), independent_ids_verified=False,
                means=[statistics.mean(col) for col in zip(*values)], anova=omnibus, pairs=result)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for flag in ["java", "jar", "rscript", "work", "out"]:
        ap.add_argument("--"+flag, required=True)
    ap.add_argument("--workbook", type=Path)
    args = ap.parse_args()
    folder = Path(args.work).resolve()
    output = Path(args.out).absolute()
    require(not output.exists(), "Choose a new output path")
    java, rscript = shutil.which(args.java), shutil.which(args.rscript)
    jar = Path(args.jar).resolve(strict=True)
    require(java and rscript, "Supply Java and Rscript")
    if args.workbook:
        raw = args.workbook.read_bytes()
    else:
        with urllib.request.urlopen(SOURCE,timeout=60) as f:
            raw = f.read()
    require(hashlib.sha256(raw).hexdigest() == DIGEST, "Unexpected P034 workbook version")
    wb = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    folder.mkdir(parents=True,exist_ok=False)
    panels = [check_panel(wb,folder,s,java,jar) for s in PANELS]
    wb.close()
    contrasts = [p for entry in panels for p in entry["pairs"]]
    write(folder/"input.tsv",["m","df","t","alpha"],((3,p["df"],abs(p["t"]),0.05) for p in contrasts))
    scripts = Path(__file__).resolve().parent
    subprocess.run([rscript,"--vanilla",scripts/"dunnett.R","input.tsv","expected.tsv"],cwd=folder,check=True)
    expected = table(folder/"expected.tsv")
    require(len(expected)==len(contrasts), "Missing reference rows")
    errors = []
    critical_errors = []
    for obs, ref in zip(contrasts, expected):
        require(math.isclose(float(ref["t"]), abs(obs["t"]), rel_tol=1e-12), "Unexpected order")
        errors.append(abs(float(ref["p"])-obs["adjusted"]))
        for sign,key in [(-1,"lower"),(1,"upper")]:
            critical_errors.append(abs((obs[key]-obs["estimate"])*sign/obs["se"] - float(ref["critical"])))
    require(max(errors)<2e-9 and max(critical_errors)<2e-8, "Dunnett reference discrepancy")
    report = dict(status="PASS",source=SOURCE,bytes=len(raw),sha256=DIGEST,panels=panels,
                  numerical_comparisons=len(contrasts),max_abs_p_error=max(errors),
                  max_abs_critical_error=max(critical_errors),
                  figure_matches=sum(p["agrees_at_printed_precision"] for p in contrasts),
                  warnings=["CXCL-10 has 74 complete workbook rows. The plot reports 75.",
                            "Pairing follows worksheet rows. No stable subject IDs are provided.",
                            "The paired standard errors use an approximate equicorrelated Dunnett reference.",
                            "Numerical validation does not establish the original Prism settings."])
    with output.open("x",encoding="utf8",newline="\n") as f:
        json.dump(report,f,indent=2,sort_keys=True,allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
