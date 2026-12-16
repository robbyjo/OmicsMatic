"""Verify original CC-GWAS Table S13 lead effects against S14 weights and the packaged contrast."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess

import openpyxl

from ccgwas_p035_release_inputs import digest
from ccgwas_p035_study import effect_check


def pairs(table):
    for row in table.values:
        label = str(row[0]).strip()
        if label.startswith("pair_"):
            yield label, row


def verify(source, jar, jar_sha256, out):
    if digest(source, "sha256") != "2cd42834410afc1884df6a393f25e5ddb1e0b12f0881c3548e552ff0d8e6218c" or digest(jar,"sha256") != jar_sha256:
        raise ValueError("Unexpected historical workbook or package")
    out.mkdir(parents=True, exist_ok=False)
    book = openpyxl.load_workbook(str(source), read_only=True, data_only=True)
    settings = {}
    for r in book["S14"].values:
        if not all(isinstance(r[i], str) and "(" in r[i] for i in (1, 2)) or "/" not in str(r[12]):
            continue
        traits = tuple(r[i].strip().split(" (", 1)[0].strip() for i in (1, 2))
        wa, wb = map(float, str(r[12]).split("/"))
        if traits in settings:
            raise ValueError("Ambiguous S14 data for " + str(traits))
        settings[traits] = (wa, wb, float(r[5])/100, float(r[8])/100)
    checks = []
    counts = Counter()
    data = out / "rounded-inputs.tsv"
    with data.open("w", newline="") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow("pair SNP A1A0_beta B1B0_beta OLS_weight_A OLS_weight_B K_A1A0 K_B1B0".split())
        for key, row in pairs(book["S13"]):
            counts[key] += 1
            wa, wb, ka, kb = settings[(row[1].strip(), row[2].strip())]
            a, b = row[9], row[12]
            snp = str(row[3]).strip()
            writer.writerow([key, snp, a.strip(), b.strip(), wa, wb, ka, kb])
            ols = effect_check(a, b, wa, wb, .0005, row[15])
            exact = effect_check(a, b, 1 - ka, kb - 1, 0, row[18])
            checks.append((key, snp, ols, exact))
    book.close()
    command = ["java","-Xmx1g","-jar",str(jar),"ccgwas","contrast","--input",str(data),
               "--out",str(out/"native"),"--no-log","--no-config"]
    with (out/"command.log").open("wb") as log:
        subprocess.run(command,stdout=log,stderr=log,check=True)
    outside = {"OLS": [], "Exact": []}
    maximum = {"OLS": 0.0, "Exact": 0.0}
    with (out/"native/contrasts.tsv").open() as f:
        output = list(csv.DictReader(f, delimiter="\t"))
    if len(output) != len(checks) or len(checks) != 313:
        raise ValueError("Different number of S13 lead effects")
    for row, (key,snp,ols,exact) in zip(output,checks):
        if row["SNP"] != snp or row["pair"] != key:
            raise ValueError("Historical input row order changed")
        for field, (predicted, difference, tolerance) in (("OLS", ols), ("Exact", exact)):
            if row[field+"_se"] != "NA" or row[field+"_pval"] != "NA":
                raise ValueError("Unexpected standard error or p-value for rounded effect-only inputs")
            maximum[field] = max(maximum[field], abs(predicted - float(row[field+"_beta"])))
            if difference > tolerance + 1e-15:
                outside[field].append({"pair":key,"printed_snp_label":snp,"difference":difference,"rounding_bound":tolerance})
    return {"paper_doi":"10.1038/s41588-021-00787-1","pmcid":"PMC8038973","workbook_sha256":digest(source,"sha256"),
            "jar_sha256":jar_sha256,"S14_pairs":len(settings),"S13_leads":len(checks),"S13_pairs_with_leads":len(counts),
            "leads_per_pair":counts,"outside_printed_rounding_bounds":outside,"maximum_native_python_difference":maximum,
            "missing_uncertainty_rows":len(output)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("source","jar","out"):
        p.add_argument(name,type=Path)
    p.add_argument("--jar-sha256",required=True)
    a=p.parse_args()
    result=verify(a.source,a.jar,a.jar_sha256,a.out)
    (a.out/"summary.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
