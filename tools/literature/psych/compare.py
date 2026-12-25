#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""R comparison of the four native psych commands and independent public table checks."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import urllib.error
import urllib.request
from study import digest, require, sheets, TRAITS

HERE = Path(__file__).resolve().parent
KMO_URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx"
KMO_HASH = "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"


def table(p):
    with p.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def error(actual, expected, tol, label):
    a, b = list(actual), list(expected)
    require(len(a) == len(b) > 0, f"Different lengths for {label}")
    diffs = [abs(float(x)-float(y)) for x, y in zip(a, b)]
    require(all(v <= tol for v in diffs), f"{label} maximum absolute error {max(diffs)} exceeds {tol}")
    return max(diffs)


def check_rows(actual, expected, keys=(), tol=1e-10):
    require(len(actual) == len(expected) > 0, "Different table lengths")
    for a, b in zip(actual, expected):
        require(all(a[k] == b[k] for k in keys), f"Unexpected key in {a}")
    return {k: error((a[k] for a in actual), (b[k] for b in expected), tol, k)
            for k in expected[0] if k not in keys}


def factors(dest, oracle, study, k):
    prefix = "p131-" + str(k) + "-"
    long = table(dest/"loadings.tsv")
    a = {(r["trait"],r["factor"]): r for r in long}
    require(len(a) == len(long) == len(TRAITS)*k, "Factor shape")
    labels = list(table(oracle/(prefix+"loadings.tsv"))[0])
    require([x["factor"] for x in table(dest/"phi.tsv")] == labels, "Factor order")
    require([x["trait"] for x in table(dest/"traits.tsv")] == TRAITS, "Trait order")
    report = {}
    for name, field in [("loadings","loading"),("structure","structure"),("weights","weight")]:
        ref = table(oracle/(prefix+name+".tsv"))
        obs = [{key: a[t,key][field] for key in labels} for t in TRAITS]
        report[name] = max(check_rows(obs, ref, tol=0.0003).values())
    for name in ("phi","traits","fit"):
        ref = table(oracle/(prefix+name+".tsv"))
        report[name] = check_rows(table(dest/(name+".tsv")), ref, tol=0.0001)
    require(sum(r["above_one"] == "true" for r in table(dest/"eigenvalues.tsv")) == 5, "Kaiser count")
    st4 = [r for r in table(study/"st4.tsv") if int(r["factors"]) == k]
    shown = [x for x in st4 if x["loading"] != "NA"]
    require(len(st4) == len(a) and len(shown) == 14, "Unexpected ST4 reporting pattern")
    for x in st4:
        require((a[x["trait"], x["factor"]]["strong"] == "true") == (x["loading"] != "NA"),
                f"ST4 membership differs for {x}")
    report["ST4"] = dict(reported=len(shown), blank=len(st4)-len(shown), classifications_checked=len(st4),
                         max_abs=error((a[x["trait"],x["factor"]]["loading"] for x in shown),
                                       (x["loading"] for x in shown), 0.00051, "ST4"))
    totals = table(dest/"variance.tsv")
    pub = json.loads((study/"provenance.json").read_text())["st4"]["models"][str(k)]
    require([x["factor"] for x in totals] == pub["columns"], "ST4 variance axis")
    for name, key in [("sum_squares","SS loadings"),("proportion","Proportion Var"),("cumulative","Cumulative Var")]:
        report["ST4"][name] = error((x[name] for x in totals), pub["contribution_rows"][key], 0.00055, name)
    ref = [r for r in table(study/"st5.tsv") if int(r["factors"]) == k]
    report["ST5"] = check_rows(table(dest/"fit.tsv"), ref, tol=0.0001)
    report["boundary_count"] = sum(float(x["ml_psi"]) in (0.005, 1.0) for x in table(dest/"traits.tsv"))
    return report


def run(args):
    study = args.study.resolve()
    root = args.out.resolve()
    root.mkdir(parents=True)
    report = {}
    oracle = root/"reference"
    oracle.mkdir()
    guide = (HERE.parents[2]/"docs/literature/factor-gwas.md").read_text(encoding="utf-8")
    (oracle/"p150.tsv").write_text(guide.split("```tsv\n")[1].split("```")[0], encoding="utf-8")
    for role in ("legacy", "ordinal", "current"):
        lib = str((args.libs/role).resolve(strict=True))
        env = dict(os.environ, R_LIBS=lib, R_LIBS_USER=lib, R_LIBS_SITE=lib)
        subprocess.run([args.rscript,"--vanilla",HERE/"reference.R",role,oracle,study],check=True,env=env)
    report["runtime"] = {r: table(oracle/("version-"+r+".tsv"))[0] for r in ("legacy","ordinal","current")}

    def execute(key, op, source, *options):
        dest = root/key
        subprocess.run([args.java,"-jar",args.jar,"psych",op,"--input",source,"--out",dest,*options],check=True)
        require(json.loads((dest/"analysis-status.json").read_text())["exit_code"] == 0, key)
        return dest

    for k in (4, 5):
        dest = execute("fa"+str(k),"fa",study/"p131.tsv","--factors", "kaiser" if k == 5 else "4",
                       "--observations","16")
        report["fa"+str(k)] = factors(dest, oracle, study, k)
    dest = execute("kmo","kmo",oracle/"p150.tsv")
    observed = table(dest/"kmo.tsv")
    report["kmo"] = check_rows(observed, table(oracle/"kmo.tsv"), ["trait"])
    for name in ("image","image-covariance"):
        report["kmo"][name] = max(check_rows(table(dest/(name+".tsv")),table(oracle/(name+".tsv"))).values())
    with urllib.request.urlopen(KMO_URL, timeout=60) as response:
        raw = response.read(4480901)
    require(digest(raw) == KMO_HASH, "P150 workbook hash mismatch")
    sheet = sheets(raw, ["ST.5"])["ST.5"]
    target = [{"trait":sheet[i+"4"].replace("Overall","overall"), "msa":sheet[i+"5"]} for i in "BCDEFGHI"]
    report["P150"] = dict(workbook_sha256=KMO_HASH, n=len(target), rounded_input=float(observed[0]["msa"]),
                          paper_table=float(target[0]["msa"]), paper_text=0.73,
                          max_abs=check_rows(observed, target, ["trait"], 0.005)["msa"])
    for key in ("complete","partial","mixed","sparse"):
        dest = execute(key,"polychoric",oracle/(key+"-input.tsv"))
        rho = table(dest/"rho.tsv")
        require([x["trait"] for x in rho] == ["Q1","Q2","Q3","Q4"], "Trait order")
        errors = check_rows(rho,table(oracle/(key+"-rho.tsv")),tol=0.0001)
        tree = check_rows(table(dest/"tree.tsv"),table(oracle/(key+"-tree.tsv")),["left","right"],tol=0.0003)
        check_rows(table(dest/"order.tsv"),table(oracle/(key+"-order.tsv")),["trait"])
        report[key] = dict(rho=max(errors.values()),height=tree["height"],
                           corrected=sum(int(x["corrected_cells"]) for x in table(dest/"pairs.tsv")))
    for i in range(3):
        key = "mediate"+str(i)
        extras = ["--adjust", "Z1" if i == 1 else "Z1,Z2"] if i else []
        dest = execute(key,"mediate",oracle/"data.tsv","--exposure","X","--mediator","M","--outcome","Y",*extras)
        report[key] = {}
        for name, fields in [("coefficients",["term"]), ("bootstrap",["iteration"]), ("summary",[])]:
            report[key][name] = check_rows(table(dest/(name+".tsv")),table(oracle/(name+str(i)+".tsv")),fields)
    with (root/"summary.json").open("x",encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS. Ten commands checked. Review P150 rounding and the P131 diagnostic sample size.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("study","libs","jar","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    parser.add_argument("--java",default="java")
    parser.add_argument("--rscript",default="Rscript")
    try:
        run(parser.parse_args())
    except (FileNotFoundError, urllib.error.URLError) as ex:
        print(f"SKIP3. Restore inputs and required software or retry the workbook URL. {ex}",
                       file=sys.stderr)
        sys.exit(3)
    except (ValueError,KeyError,IndexError,OSError,subprocess.CalledProcessError) as ex:
        print(f"FAIL2. Check input versions, warnings and numerical differences. {ex}",file=sys.stderr)
        sys.exit(2)
