#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare within-cohort differences with independent R calculations and optional METAL."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree

from contrast_forests import extract

ROOT = Path(__file__).resolve().parents[3]
DOC = ROOT / "docs/literature"
HEADER = "COHORT MARKER ALLELE1 ALLELE2 STRAND STRATUM EFFECT STDERR"
STUDY = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649558.1/"
SCRIPT = ("https://raw.githubusercontent.com/JesperQT/APOEstratGWAS/"
          "1f733e5efbe8a31fa6b86e085c24989fe839775f/2_APOE_STRATA_ANALYSIS")
PAPER = "3fce222355b45db856e7ebd5e604983d46ad4edbd1a923a3da3853172f10a73f"
CODE = "dcd33a0e7a8fcfc04f6421539fc1f7c7fc5b5bdf51079a83026864b67a822517"
LIMIT = 0.05 / 29


def check(ok, label):
    if not ok:
        raise ValueError(label)


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read(file):
    with file.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def write(p, header, rows):
    with p.open("x", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def number(text):
    return float(text.replace("−", "-").replace(" × 10", "e"))


def sources(folder):
    import openpyxl
    paper, script = folder / "P107.xml", folder / "2_APOE_STRATA_ANALYSIS"
    check(sha(paper) == PAPER and sha(script) == CODE, "Article or analysis script changed")
    roles = json.loads((DOC / "snptest/STUDY-REFERENCES.json").read_text(encoding="utf8"))["objects"]
    pdf, workbook = [folder / obj["local_name"] for obj in roles[:2]]
    for path, record in zip((pdf, workbook), roles):
        check(sha(path) == record["sha256"], path.name)
    check("METAL software" in script.read_text(encoding="utf8"), "Author script")
    xml = ElementTree.parse(paper)
    text = lambda element: " ".join("".join(element.itertext()).split())
    methods = [text(p) for p in xml.find("body").iter("p")]
    check("0.05/29" in methods[43] and "METAL (v2020-05-05)" in methods[43]
          and "both the ε33 and ε44 + ε43" in methods[44], "Study design")
    table = list(xml.iter("table"))[1]
    records = [[text(cell) for cell in row] for row in table.find("tbody")]
    printed = {r[1]: dict(coord=r[0].lower().replace(",", "").replace(" ", ""), locus=r[3],
                          delta=number(r[4]), se=number(r[5]), p=number(r[6])) for r in records}
    check(len(records) == len(printed) == 28, "Main Table 2 roster")
    book = openpyxl.load_workbook(workbook, read_only=True, data_only=True)
    try:
        tab = list(book["Supp Table 8 Strata effect diff"].values)
        extra = {r[2] for r in tab[11:40]}
        check(len(extra) == 29 and extra - printed.keys() == {"rs3740688"}, "Separate sensitivity roster")
        check("ε33 (refrence)" in tab[3][1] and "γε43+ε44 is the reference" in methods[44],
              "Different mixed-model reference descriptions")
    finally:
        book.close()
    rows = extract(pdf)
    hits = {k for k, v in printed.items() if v["p"] < LIMIT}
    check(len(rows) == 49 and len(hits) == 7 and {r["marker"] for r in rows} == hits,
          "Plotted marker set differs from Table 2")
    for r in rows:
        ref = printed[r["marker"]]
        check(r["coord"].lower() == ref["coord"] and r["locus"] == ref["locus"], r["marker"])
    return printed, rows


def inputs(folder, rows):
    # Known signed beta values, allele reversals, missing partners and unequal precisions.
    pairs = """west x C A - e33 .2 .3
east x T G + e43+e44 .9 .6
north x G T + e33 .1 .3
south x G T + e43+e44 .1 .3
east x C A - e33 .1 .8
west x A C - e43+e44 -.7 .4
west y A C + e33 .5 .2
west y A C + e43+e44 .6 .01
east y A C + e33 .1 .01
east y A C + e43+e44 .2 .2
north z G A + e43+e44 .45 .04
north z G A + e33 .25 .03
south z C T - e33 .25 .03
south z C T - e43+e44 .38 .04"""
    write(folder/"paired.tsv", HEADER, [s.split() for s in pairs.splitlines()])
    # The archived estimates are e44 alone. This checks a distinct contrast.
    controls = json.loads((DOC/"snptest/STUDY-FORESTS.json").read_text(encoding="utf8"))
    dose = []
    for panel in controls["figures"].values():
        for stratum in ("e33", "e44"):
            for name, item in panel["strata"][stratum]["approximate_row_effects"].items():
                if name != "meta" and not name.endswith("_noage"):
                    dose.append([name, panel["locus"], "-", "-", "+", stratum, item["beta"], item["SE_approx"]])
    check(len(dose) == 29, "Dose-control count")
    write(folder/"sensitivity.tsv", HEADER, dose)
    cases = {"paired": ("e43+e44", "e33", 6), "sensitivity": ("e44", "e33", 13)}
    # Keep signs exactly as plotted. Never infer a counted allele from the coordinate label.
    for case, subset in (("visible", rows), ("omit-bonn", [r for r in rows if r["boundary"] != "both"]),
                         ("interior", [r for r in rows if r["boundary"] == "none" and not r["clipped"]])):
        write(folder/(case+".tsv"), HEADER.replace(" STRATUM", ""), [
            [r["cohort"], r["marker"], "-", "-", "+", r["effect"], r["se"]] for r in subset])
        cases[case] = ("e43+e44", "e33", len(subset))
    return cases


def prepare_metal(folder, estimates):
    # R has already aligned the effect directions. Send just marker, delta and SE.
    folder.mkdir()
    studies = defaultdict(list)
    for row in estimates:
        studies[row["COHORT"]].append((row["MARKER"],row["delta"],row["se"]))
    commands = ["SCHEME STDERR", "MARKER MARKER", "EFFECT EFFECT", "STDERR SE",
                "EFFECT_PRINT_PRECISION 12", "STDERR_PRINT_PRECISION 12"]
    for i, values in enumerate(studies.values(), 1):
        name = f"study{i}.tsv"
        write(folder / name,"MARKER EFFECT SE",values)
        commands.append("PROCESS "+name)
    commands.extend(["OUTFILE reference .tbl", "ANALYZE HETEROGENEITY", "QUIT"])
    (folder/"analysis.txt").write_bytes(("\n".join(commands)+"\n").encode("ascii"))


def check_metal(path, observed, cohorts, eligible):
    # METAL sees eligible cohorts in the order of the R merge. Java includes
    # unmatched cohorts in initial input order. Match the directions by ID.
    metal_order = list(dict.fromkeys(r["COHORT"] for r in eligible))
    java_order = [r["COHORT"] for r in cohorts]
    rows = read(path)
    check(len(rows) == len(observed) and {v["MarkerName"] for v in rows} == observed.keys(), "METAL marker roster")
    for row in rows:
        j = observed[row["MarkerName"]]
        signs = dict(zip(java_order, j["Direction"], strict=True))
        check("".join(signs[c] for c in metal_order) == row["Direction"], ("Direction",row,j))
        check(all(signs[c] == "?" for c in signs.keys()-set(metal_order)), "Unexpected direction")
        for field, tol in (("Effect",6e-12),("StdErr",6e-12),("HetChiSq",0.00051),
                           ("HetISq",.051),("HetDf",0)):
            check(abs(float(row[field])-float(j[field])) <= tol, (field,row,j))
        check(math.isclose(float(row["P-value"]), 10**float(j["log10P"]), rel_tol=0.00051), ("P",row,j))
        check(math.isclose(float(row["HetPVal"]), 10**float(j["metalLog10HetP"]), rel_tol=0.00051),
              ("heterogeneity",row,j))


def compare(args, case, spec):
    left, right, count = spec
    src = (args.out/(case+".tsv")).resolve()
    directory = args.out/case
    directory.mkdir()
    paired = "STRATUM" in read(src)[0]
    command = ["metal-native","--contrast","p107"] if case == "paired" else [
        "metal-native","--contrast","difference","--strata",left+","+right,"--tests","29"]
    command += ["--estimates" if paired else "--differences",src,"--out",directory/"fit","--no-config","--no-log"]
    subprocess.run([args.java,"-jar",args.jar,*command], check=True, timeout=120)
    subprocess.run([args.rscript,"--vanilla", Path(__file__).with_name("contrast_reference.R"),
                    src,directory,left,right], check=True, timeout=120)
    expected = read(directory/"eligible.tsv")
    verified = {(r["MARKER"], r["COHORT"]): r for r in expected}
    observed = read(directory/"fit/contrasts.tsv")
    complete = {(r["MARKER"], r["COHORT"]): r for r in observed if r["STATUS"] in ("MATCHED","SUPPLIED")}
    check(complete.keys()==verified.keys() and len(complete)==len(expected)==count, ("Pair roster",case))
    check(len(observed)==len({(r["MARKER"],r["COHORT"]) for r in read(src)}), "Missing pair audit")
    for k, row in complete.items():
        for field in ("DELTA","SE"):
            check(math.isclose(float(row[field]), float(verified[k][field.lower()]),
                               rel_tol=1e-12, abs_tol=1e-14), (k,field))
    pooled = read(directory/"fit/primary.tsv")
    java = {v["MarkerName"]:v for v in pooled}
    reference = read(directory/"pooled.tsv")
    check(len(pooled)==len(java)==len(reference) and {r["MarkerName"] for r in reference}==java.keys(), case)
    errors = defaultdict(float)
    for r in reference:
        actual = java[r["MarkerName"]]
        for field in sorted(r.keys()-{"MarkerName"}):
            diff = abs(float(actual[field])-float(r[field]))
            check(diff <= 2e-10, (field,case,actual[field],r[field]))
            errors[field] = max(errors[field], diff)
        check((float(r["log10P"]) < math.log10(LIMIT)) == (actual["Pass"]=="YES"), ("Decision",case))
    folder = directory/"metal"
    prepare_metal(folder,expected)
    if args.metal:
        subprocess.run([args.metal.resolve(),"analysis.txt"],cwd=folder,check=True,timeout=120)
        check_metal(folder/"reference1.tbl", java, read(directory/"fit/cohorts.tsv"), expected)
    return dict(rows=len(read(src)),contributing=count,unpaired=len(observed)-len(complete),
                max_abs_errors=dict(sorted(errors.items())),results=java)


def check_study(results, panels, table):
    audit = {}
    for rec in panels:
        marker = rec["marker"]
        if marker in audit:
            continue
        reported = table[marker]
        entry = {"reported":reported, "diamond":rec["diamond_effect"], "pixels_per_unit":rec["pixels_per_unit"]}
        for case in ("visible","omit-bonn","interior"):
            fit = results[case]["results"][marker]
            entry[case] = dict(delta=float(fit["Effect"]), p=10**float(fit["log10P"]),
                               distance_pixels=(float(fit["Effect"])-entry["diamond"])*entry["pixels_per_unit"],
                               agrees=(fit["Pass"]=="YES")== (reported["p"] < LIMIT))
        audit[marker] = entry
    for case in ("visible","omit-bonn"):
        check({k for k,v in audit.items() if not v[case]["agrees"]}=={"rs867230"}, ("Decision mismatch",case))
        check(all(abs(v[case]["distance_pixels"]) < .5 for k,v in audit.items() if k!="rs867230"),
              "Check digitization against the plotted diamonds")
    return audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--metal", type=Path, help="Optional local METAL 2020-05-05 executable")
    args = parser.parse_args()
    before = sha(args.jar)
    table, panels = sources(args.source)
    args.out.mkdir()
    runs = {case:compare(args,case,spec) for case,spec in inputs(args.out,panels).items()}
    study = check_study(runs,panels,table)
    check(sha(args.jar)==before,"JAR changed")
    report = dict(jar_sha256=before,metal_executed=bool(args.metal),cases=runs,study=study,
                  plotted_rows=panels,main_rows=len(table),planned_family=29,
                  mixed_model_extra="rs3740688",threshold=LIMIT)
    (args.out/"checked.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print("PASS. Read checked.json. CLU differs from Table 2. Estimates from plots are approximate.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ModuleNotFoundError) as exc:
        print("SKIP3. Restore dependencies and source inputs.",exc,file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, IndexError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the comparison files and runtime versions.",exc,file=sys.stderr)
        sys.exit(2)
