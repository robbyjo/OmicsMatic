#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native population lookup and QC against public, pinned inputs and exact rational controls."""
import argparse
import csv
import hashlib
import json
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from decimal import Decimal as D, ROUND_HALF_UP
from fractions import Fraction as Q
from itertools import product
from pathlib import Path


# gnomAD 2.1.1 genomes, 22:22200345-22212700, tabix -h with header and LF endings.
SITES = "27424014a3b9e133d429cfd7d5552813882eabcdf1b9c3c1359db0fa4fa56c2f"
S5 = "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7"
CONFIG = "population\tsource\trelease\tgenome_build\tvcf\tindex\tac\tan\taf\n"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def launch(command, work, name, *args):
    folder = work / name
    proc = subprocess.run([*command, *args, "--out", folder], cwd=work, timeout=300, capture_output=True)
    check(proc.returncode == 0, proc.stderr[-750:])
    check(json.loads((folder / "analysis-status.json").read_text())["exit_code"] == 0, "Invalid status")
    return folder


def audit_s5(command, work, path):
    folder = launch(command, work, "r037", "--profile", "r037", "--input", path)
    with zipfile.ZipFile(path) as book:
        strings = ["".join(c.itertext()) for c in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        rows = ET.fromstring(book.read("xl/worksheets/sheet5.xml")).findall(".//{*}row")[3:]
    results = table(folder / "published.tsv")
    check(len(rows) == len(results) == 95, "Unexpected R037 input size")
    tested = rare = nfe = zeros = 0
    unresolved = []
    for i, (cells, result) in enumerate(zip(rows, results), 4):
        fields = {}
        for cell in cells.findall("{*}c"):
            raw = cell.findtext("{*}v")
            if raw is not None:
                fields[cell.get("r").rstrip("0123456789")] = strings[int(raw)] if cell.get("t") == "s" else raw
        check(int(result["source_row"]) == i and fields["C"] == result["id"], f"Wrong S5 row {i}")
        for col, key in zip("ABDEFG", ["phecode", "trait", "chrom", "pos", "nea", "ea"]):
            check(fields[col] == result[key], f"Changed S5 metadata {i}, {col}")
        maf = {}
        for col, key in zip("HNOQR", ["tpmi_eaf", "afr", "amr", "sas", "nfe"]):
            raw = fields.get(col, "NA")
            check(result[key+"_raw"] == raw, f"Changed raw S5 field {i}, {col}")
            afkey = key if col == "H" else key+"_af"
            if raw == "NA":
                check(result[afkey] == "NA" and result[key+"_maf"] == "NA", f"Filled missing AF {i}")
                continue
            displayed = D(raw).quantize(D("0.001"), rounding=ROUND_HALF_UP)
            check(D(result[afkey]) == displayed, f"Changed displayed AF {i}")
            if col != "H":
                maf[key] = min(displayed, 1-displayed)
                check(D(result[key+"_maf"]) == maf[key], f"Wrong displayed MAF {i}")
        if len(maf) == 4:
            tested += 1
            condition = max(maf.values()) < D("0.05")
            rare += condition
            four = "YES" if condition else "NO"
        else:
            unresolved.append(i)
            four = "UNRESOLVED"
        second = "UNRESOLVED"
        if "nfe" in maf:
            second = "YES" if maf["nfe"] < D("0.01") else "NO"
            nfe += second == "YES"
            zeros += D(result["nfe_af"]) == 0
        check(result["four_maf_lt_005"] == four and result["nfe_maf_lt_001"] == second, f"Wrong screen {i}")
    check((tested,rare,nfe,zeros,unresolved) == (92,30,33,26,[52,67,82]), "R037 totals changed")
    summary = table(folder / "summary.tsv")
    check([int(r["yes"]) for r in summary] == [rare,nfe] and all(r["agreement"] == "MATCH" for r in summary),
          "Unexpected R037 report")
    return dict(rows=len(rows), assessed=tested, all_four_below_005=rare, nfe_below_001=nfe,
                displayed_nfe_zero=zeros, unresolved_sheet_rows=unresolved, raw_and_display_fields_checked=True)


def check_sites(command, work, source):
    groups = {"ALL": "", "AFR": "_afr", "AMR": "_amr", "EAS": "_eas", "NFE": "_nfe"}
    sites = {}
    with source.open(encoding="utf8") as vcf:
        for line in vcf:
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filt, raw = line.rstrip().split("\t")
            key = ":".join([chrom,pos,ref,alt])
            check(key not in sites and "," not in alt, "Expected distinct split sites")
            info = dict(x.split("=", 1) for x in raw.split(";") if "=" in x)
            sites[key] = (filt, {p: (int(info["AC"+s]), int(info["AN"+s]), D(info["AF"+s]))
                                for p, s in groups.items()})
    check(len(sites) == 1284, "Region size changed")
    panel = work / "populations.tsv"
    panel.write_bytes((CONFIG+"".join(f"{p}\tgnomAD_genomes\t2.1.1\tGRCh37\t{source}\t.\tAC{s}\tAN{s}\tAF{s}\n"
                                      for p,s in groups.items())).encode())
    query = work / "variants.tsv"
    query.write_bytes(("variant_id\n"+"\n".join(reversed(sites))+"\n").encode())
    folder = launch(command, work, "population", "--profile", "annotate", "--input", query,
                    "--panels", panel, "--build", "GRCh37", "--max-af", ".01", "--relation", "lt")
    values = table(folder / "frequencies.tsv")
    cases = table(folder / "screening.tsv")
    check(len(values) == len(sites)*len(groups) and len(cases) == len(sites), "Incomplete lookup")
    for (key,pop), row in zip(product(reversed(sites), groups), values):
        filt, data = sites[key]
        check((row["variant_id"],row["population"],row["filter"]) == (key,pop,filt), "Join or order mismatch")
        check((int(row["allele_count"]),int(row["allele_number"]),D(row["alt_frequency"])) == data[pop],
              f"Reference values differ for {key} in {pop}")
        check(row["status"] == ("OK" if filt == "PASS" else "FILTERED"), "Incorrect filter")
    for key, case in zip(reversed(sites), cases):
        filt, data = sites[key]
        expected = "UNRESOLVED" if filt != "PASS" else (
            "PASS" if max(x[2] for x in data.values()) < D(".01") else "EXCLUDE")
        check((case["variant_id"],case["decision"]) == (key,expected), "Changed decision")
    return dict(sites=len(sites), groups=list(groups), values=len(values),
                statuses=dict(Counter(v["status"] for v in values)),
                illustrative_strict_001=dict(Counter(c["decision"] for c in cases)))


def minor(af):
    p = Q(af)
    return min(p,1-p)


def compare_r048(command, work):
    study = ["variant_id\tstudy_af\tcall_rate\tdiff_p\thwe_control_p\thwe_case_p"]
    vcf = ["##fileformat=VCFv4.2", *[f'##INFO=<ID={t},Number=A,Type=Float,Description="Synthetic">'
           for t in ("AF_nfe","EUR_AF","AF")], "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"]
    expectations = []
    controls = [(".95","1e-4","1e-5","1e-12"),(".98","1","1","1"),(".979999","1","1","1"),
                (".9499","9e-5","9e-6","9e-13")]
    grid = product(["C","T"], ["0",".00999",".01",".2",".3",".5",".99","1"],
                   ["0",".01",".2",".5",".9","."], [".01",".3",".5","1"], [".44999",".55","."], controls)
    for i, (alt, af, nfe, top, eur, qc) in enumerate(grid, 1):
        key = f"1:{i}:A:{alt}"
        study.append("\t".join([key,af,*qc]))
        vcf.append(f"1\t{i}\t.\tA\t{alt}\t.\tPASS\tAF_nfe={nfe};EUR_AF={eur};AF={top}")
        p = minor(af)
        call,diff,ctrl,case = map(Q,qc)
        fails = []
        unknown = []
        if p == 0:
            fails.append("MONOMORPHIC")
        if call < (Q(".98") if p < Q(".01") else Q(".95")):
            fails.append("CALL_RATE")
        for label,value,limit in [("DIFF_P",diff,"1e-4"), ("HWE_CONTROL_P",ctrl,"1e-5"),
                                  ("HWE_CASE_P",case,"1e-12")]:
            if value < Q(limit):
                fails.append(label)
        if alt == "T":
            if eur == ".":
                unknown.append("EUR_MISSING_FREQUENCY")
            elif minor(eur) >= Q(".45"):
                fails.append("STRAND_AMBIGUOUS")
        numbers = []
        for pop, value, threshold in [("NFE",nfe,".025"), ("TOPMED",top,".125")]:
            ratio = None
            if value == ".":
                unknown.append(pop+"_MISSING_FREQUENCY")
            else:
                q = minor(value)
                if p+q == 0:
                    unknown.append(pop+"_UNDEFINED")
                else:
                    ratio = (p-q)**2/((p+q)*(2-p-q))
                    if ratio > Q(threshold):
                        fails.append(pop+"_DIFFERENCE")
            numbers.append(ratio)
        decision = "EXCLUDE" if fails else "UNRESOLVED" if unknown else "PASS"
        expectations.append((key,decision,",".join(fails) or ".",",".join(unknown) or ".",numbers))
    path = work / "qc.tsv"
    path.write_bytes(("\n".join(study)+"\n").encode())
    (work / "qc.vcf").write_bytes(("\n".join(vcf)+"\n").encode())
    spec = work / "qc-panels.tsv"
    spec.write_bytes((CONFIG+"".join(f"{pop}\tsynthetic\t1\tGRCh38\tqc.vcf\t.\t.\t.\t{tag}\n" for pop,tag in
                                     [("NFE","AF_nfe"), ("TOPMED","AF"), ("EUR","EUR_AF")])).encode())
    folder = launch(command, work, "r048", "--profile", "r048", "--input", path,
                    "--panels", spec, "--build", "GRCh38")
    rows = table(folder/"screening.tsv")
    check(len(rows) == len(expectations), "Incorrect number of R048 records")
    for (key,decision,fail,missing,ratios), row in zip(expectations, rows):
        check((row["variant_id"],row["decision"],row["failed"],row["unresolved"]) ==
              (key,decision,fail,missing), f"Incorrect decision or reason at {key}")
        for name, value in zip(["nfe_difference","topmed_difference"],ratios):
            check(row[name] == "." if value is None else abs(Q(row[name])-value) < Q("1e-32"), name)
    return dict(synthetic_variants=len(rows), status_counts=dict(Counter(r["decision"] for r in rows)),
                exact_rational_classification=True, absolute_error_below="1e-32")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java","jar","workbook","sites","work","out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    check(not args.out.exists(), "Choose a fresh report")
    work.mkdir()
    java, jar, book, sites = [p.resolve(strict=True) for p in (args.java,args.jar,args.workbook,args.sites)]
    baseline = sha(jar)
    check(sha(book) == S5 and sha(sites) == SITES, "Check the two pinned inputs")
    command = [java,"-jar",jar,"study-stats","population-frequency","--no-config","--no-log"]
    report = dict(r037=audit_s5(command,work,book), gnomad=check_sites(command,work,sites),
                  r048=compare_r048(command,work), workbook_sha256=S5, sites_sha256=sha(sites),
                  status="PASS")
    check(sha(jar) == baseline and sha(book) == S5 and sha(sites) == SITES,
          "Input changed during validation")
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
