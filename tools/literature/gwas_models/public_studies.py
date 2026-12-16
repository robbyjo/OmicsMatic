"""Public GWAS table checks and replication power sensitivity analysis."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import median
import subprocess
import sys
import urllib.request

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from emmax_study_tables import Workbook, p102, p248

SOURCES = {
    "R009": ("PMC12513836.1/41588_2025_2364_MOESM4_ESM.xlsx",
             "87006b41762ad6c8ede3902bd0adf1c6ab44f00997f8435d6c65c6d26fb6e113"),
    "R037": ("PMC12675292.1/41586_2025_9350_MOESM3_ESM.xlsx",
             "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7"),
    "P102": ("PMC11549052.1/41588_2024_1957_MOESM3_ESM.xlsx",
             "feda1143a43689b5c44d044dfa68a9d4dd16a71903c9adf48db7e526b39648a1"),
    "P248": ("PMC13447089.1/41588_2026_2682_MOESM4_ESM.xlsx",
             "30c54a0dbfd8c7af7a5b67fad877cdb8c0912f9f821d0c3ba825c04099702640"),
}


def fetch(key, directory):
    name, expected = SOURCES[key]
    if directory:
        raw = (directory / Path(name).name).read_bytes()
    else:
        with urllib.request.urlopen("https://pmc-oa-opendata.s3.amazonaws.com/" + name, timeout=200) as response:
            raw = response.read()
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Publisher file changed for " + key)
    return Workbook(io.BytesIO(raw))


def scores(book):
    def read(name):
        table = [r for n, r in book.rows(name) if n >= 4]
        result = {(r["A"], r["B"]): r for r in table}
        assert len(result) == len(table) == 289
        return result

    base, alt = read("Table.S9"), read("Table.S10")
    assert set(base) == set(alt)
    result = {}
    for binary, col in [(True, "C"), (False, "I")]:
        selected = [k for k in base if ("C" in base[k]) == binary]
        assert all(("C" in alt[k]) == binary for k in selected)
        a = [float(base[k][col]) for k in selected]
        b = [float(alt[k][col]) for k in selected]
        assert all(math.isfinite(x) for x in a+b)
        result["binary_auc" if binary else "quantitative_r_squared"] = dict(
            traits=len(selected), LDpred2_median=median(a), lassosum2_median=median(b),
            LDpred2_larger=sum(x > y for x, y in zip(a,b)),
            equal=sum(x == y for x, y in zip(a,b)),
            lassosum2_larger=sum(x < y for x, y in zip(a,b)))
    return result

def replication(book, args):
    n = 219015
    by_key = {(r["B"], r["A"]+"."+r["P"]): r for i, r in book.rows("STX6") if i>2}
    assert len(by_key)==27
    published = {}
    indicators = Counter()
    for sheet in ("STX8", "STX9"):
        for i, r in book.rows(sheet):
            if i == 1:
                continue
            key = (r["E"],r["D"])
            assert key not in published and key in by_key and r["A"]=="Dominant"
            published[key] = r
            assert (float(by_key[key]["M"]) < .05) == (r["F"]=="Yes")
            indicators[r["E"]+"/"+r["F"]] += 1
    assert published.keys()==by_key.keys()
    cases = {}
    # The exact power inputs were not deposited. Treat MAC/(2N) as a sensitivity assumption.
    table = args.out / "scenarios.tsv"
    with table.open("w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow("id family n maf effect alpha true_model test_model sd_y case_rate".split())
        for key, r in published.items():
            binary = r["E"]=="T2D"
            for sd in ([None] if binary else [5,6,7,8]):
                label = "T2D" if binary else "BMI_sd_"+str(sd)
                ident = label+"_"+r["D"]
                cases[ident] = (label,float(r["C"]))
                w.writerow([ident,"logistic" if binary else "linear",n,int(by_key[key]["N"])/(2*n),
                            r["B"],.05,"dominant","dominant",sd or "NA",32462/n if binary else "NA"])
    subprocess.run([args.java, "-jar", args.jar, "study-stats", "genpwr", "--input", table,
                    "--out",args.out/"power","--no-log","--no-config"],check=True)
    errors = {}
    with (args.out/"power/results.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            group,reported = cases.pop(row["id"])
            errors.setdefault(group,[]).append(abs(float(row["power"])-reported))
    assert not cases
    return dict(linked=len(by_key),replication_status=dict(indicators),
                assumptions="N 219015, 32462 T2D cases. MAC divided by 2N. Dominant truth and test. BMI SD varied from 5 to 8. Rounded published effects.",
                sensitivity={k:dict(rows=len(v),within_half_percentage_point=sum(d<=.005 for d in v),
                                    median_absolute_difference=median(v),max_absolute_difference=max(v)) for k,v in errors.items()})


def oilseed(book):
    detail, cross = p102(book)
    aliases = {r["B"].strip().casefold(): r["A"].strip()
               for n, r in book.rows("Table S 14") if n > 1 and r.get("A") and r.get("B")}
    results = {}
    for name, dictionary in [("literal", {}), ("table_14", aliases)]:
        scores = []
        for _, gene, label, reported in cross:
            key = (gene,label) if (gene,label) in detail else (gene,dictionary.get(label.casefold(),label))
            values = detail.get(key, [])
            if values:
                scores.append(min(abs(math.log10(reported) - math.log10(p)) for p in values))
        results[name] = dict(rows=len(cross), pairs_found=len(scores),
                             p_agree=sum(d < 1e-12 for d in scores))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--local", type=Path, help="Folder with the published workbooks, otherwise fetch from PMC")
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    report = {"sources": SOURCES, "R009": replication(fetch("R009", args.local),args),
              "R037": scores(fetch("R037", args.local)),
              "P102": oilseed(fetch("P102", args.local)), "P248": p248(fetch("P248", args.local))}
    (args.out / "study.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
