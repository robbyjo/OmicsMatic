#!/usr/bin/env python3
"""Reproduce R010/R040/R042 public workbook and independent assay checks."""
import argparse
import csv
import json
import math
import statistics
from collections import Counter
from pathlib import Path

CLASSES = ("HDL", "IDL", "LDL", "VLDL")
SOURCE = "https://www.metabolomicsworkbench.org/rest/study/study_id/ST001785/mwtab"


def read_tsv(path):
    with path.open(encoding="utf8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows):
    with path.open("x", encoding="utf8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:"NA" if isinstance(v, float) and math.isnan(v) else v for k,v in row.items()})


def write_stats(path, payload):
    with path.open("x", encoding="utf8") as handle:
        json.dump(payload, handle, indent=2, allow_nan=False)
        handle.write("\n")


def number(value):
    if value in (None, "", "NA", "NaN", "-"):
        return math.nan
    return float(str(value).replace(",", "").strip())


def prepare(directory):
    release = json.loads((directory / "control-wb").read_text())[0]
    assay = release["NMR_METABOLITE_DATA"]
    assert assay["Units"] == "mg/dL"
    input_rows = {r["Metabolite"]: r for r in assay["Data"]}
    samples = [k for k in next(iter(input_rows.values())) if k != "Metabolite"]
    assert len(input_rows) == 28 and len(samples) == 844 and len(set(samples)) == len(samples)
    for row in input_rows.values():
        assert set(row) == set(samples) | {"Metabolite"}
    for derived in (False, True):
        normalized, expected = [], []
        for index, sample in enumerate(samples, 1):
            x = {"eid": index, "visit_index": 0}
            ratios = {"eid": index}
            for label in CLASSES:
                prefix = "Lipoprotein Main Fractions_ "
                c = number(input_rows[prefix + "Cholesterol_ " + label][sample])
                fc = number(input_rows[prefix + "Free Cholesterol_ " + label][sample])
                # mg/dL to mmol/L for cholesterol (386.65 g/mol); C and FC use the same scale.
                x[label + "_C"] = c * (10 / 386.65)
                x[label + "_FC"] = fc * (10 / 386.65)
                ratios[label + "_FC_pct_C"] = 100 * fc / c
                if derived:
                    x[label + "_CE"] = x[label + "_C"] - x[label + "_FC"]
                    ratios[label + "_CE_pct_C"] = 100 * (c - fc) / c
                    ratios[label + "_FC_by_CE"] = fc / (c - fc)
            apo = number(input_rows["Main Parameters_ Apo-B100_ Apo-B100"][sample])
            a1 = number(input_rows["Main Parameters_ Apo-A1_ Apo-A1"][sample])
            x.update(ApoB=apo / 100, ApoA1=a1 / 100)  # mg/dL to g/L
            ratios["ApoB_by_ApoA1"] = apo / a1
            normalized.append(x)
            expected.append(ratios)
        prefix = "derived" if derived else "measured"
        write_tsv(directory / (prefix + ".tsv"), normalized)
        write_tsv(directory / (prefix + "-expected.tsv"), expected)


def workbook_rows(path, sheet, header_number):
    import openpyxl
    workbook = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        iterator = iter(workbook[sheet].values)
        for _ in range(header_number - 1):
            next(iterator)
        header = next(iterator)
        return [dict(zip(header, r)) for r in iterator if r and r[0] is not None]
    finally:
        workbook.close()


def papers(directory):
    dictionary = read_tsv(directory / "nmr-info.tsv")
    lookup = {r["Biomarker"]: r for r in dictionary}
    primary = {k for k,r in lookup.items() if r["Nightingale"] == "TRUE"}
    r010 = workbook_rows(directory / "R010.xlsx", "ST1", 3)
    sentinels = workbook_rows(directory / "R010.xlsx", "ST2", 3)
    r040 = workbook_rows(directory / "R040.xlsx", "TableS28", 4)
    r042 = workbook_rows(directory / "R042.xlsx", "Table S1", 1)
    rg = workbook_rows(directory / "R042.xlsx", "Table S2", 1)
    identifiers = {r["Biomarker"] for r in r010}
    traits = {r["trait"] for r in r042}
    selected = {}
    for cohort in ("BBJ1", "UKB1"):
        items = [r for r in r040 if r["Cohort"] == cohort]
        seen = {r["Biomarker"] for r in items}
        counts = [number(r["Nmax"]) for r in items]
        selected[cohort] = dict(rows=len(items), distinct_traits=len(seen),
            reference_ids_found=len(seen & lookup.keys()), absent_ids=sorted(seen - lookup.keys()),
            missing_from_table=sorted(lookup.keys() - seen), nmax_range=[min(counts), max(counts)],
            extended_rows=sum(r["Biomarker"] not in primary for r in items))
    return dict(ukbnmr_dictionary={"rows":len(lookup),"nightingale":len(primary)},
        R010=dict(traits=len(identifiers), package_primary_only=sorted(primary-identifiers),
            workbook_only=sorted(identifiers-primary), association_rows=len(sentinels),
            regions=len({r["region"] for r in sentinels}), association_phenotypes=len({r["pheno"] for r in sentinels}),
            first_row={k:sentinels[0][k] for k in ["rsid","pheno","Effect","StdErr","logP"]}),
        R040=selected, R042=dict(traits=len(traits), package_primary_only=sorted(primary-traits),
            workbook_only=sorted(traits-primary), representative=sum(r["part_of_representative_56_traits"] is True for r in r042),
            genetic_correlation_rows=len(rg), rg_range=[min(r["rg"] for r in rg), max(r["rg"] for r in rg)],
            rg_median=statistics.median(r["rg"] for r in rg),
            ala_his={r["trait"]:r for r in rg if r["trait"] in ("Ala","His")}))


def compare(directory):
    output = {}
    for name in ("measured", "derived"):
        expected = read_tsv(directory / (name + "-expected.tsv"))
        raw = read_tsv(directory / (name + ".tsv"))
        stock = read_tsv(directory / (name + "-original.tsv"))
        native = read_tsv(directory / name / "ratios.tsv")
        assert len(expected) == len(raw) == len(stock) == len(native) == 844
        fields = set(expected[0]) - {"eid"}
        assert set(stock[0])-set(raw[0]) == set(native[0])-set(raw[0]) == fields
        e = {k:[] for k in fields}
        deviations = Counter()
        classified = Counter()
        for r, a, b in zip(expected, stock, native):
            assert r["eid"] == a["eid"] == b["eid"]
            for k in fields:
                target, original, normal = map(number, (r[k], a[k], b[k]))
                if math.isnan(target):
                    assert math.isnan(original) and math.isnan(normal)
                    classified["matching_missing_cells"] += 1
                    continue
                assert all(math.isfinite(v) for v in (target, original, normal))
                assert math.isclose(target, normal, rel_tol=1e-12, abs_tol=1e-12)
                assert math.isclose(target, original, rel_tol=1e-12, abs_tol=1e-12)
                e[k].append(normal)
                deviations["native_vs_independent"] = max(deviations["native_vs_independent"], abs(normal - target))
                deviations["stock_vs_independent"] = max(deviations["stock_vs_independent"], abs(original - target))
                deviations["native_vs_stock"] = max(deviations["native_vs_stock"], abs(normal - original))
                if k.endswith("_pct_C") and not 0 <= normal <= 100:
                    classified["percentages_outside_0_100"] += 1
        output[name] = dict(samples=len(expected), compared_ratios=len(fields), compared_values=len(fields)*len(expected),
            max_abs_differences=dict(deviations), ranges={k:[min(v),statistics.median(v),max(v)] for k,v in sorted(e.items())},
            observed_values=sum(map(len,e.values())), classifications=dict(classified))
    return output


def donor_publication(directory):
    from xml.etree import ElementTree

    study = json.loads((directory / "control-wb").read_text())[0]
    factors = {r["Sample ID"]:r["Factors"]["Gender"] for r in study["SUBJECT_SAMPLE_FACTORS"]}
    rows = {r["Metabolite"].replace("Lipoprotein Main Fractions_ ", "").replace("_ ", ", ").casefold():r
            for r in study["NMR_METABOLITE_DATA"]["Data"] if r["Metabolite"].startswith("Lipoprotein Main Fractions_")}
    tables = {q.findtext("label"):q for q in ElementTree.parse(directory / "donor.xml").iter("table-wrap")}
    def cells(row):
        return [" ".join("".join(c.itertext()).split()) for c in row]
    referenced = {}
    for row in list(tables["Table 2"].iter("tr"))[2:]:
        t = cells(row)
        referenced[t[1].casefold()] = [s.replace("*", "").strip() for s in t[2:4]]
    auc = {cells(r)[1].casefold():float(cells(r)[2]) for r in list(tables["Table 3"].iter("tr"))[1:]}
    differences = {"mean_mg_dl":[], "mean_blank_zero":[], "median_mg_dl":[], "auc":[], "auc_blank_zero":[]}
    precision = []
    for name, row in rows.items():
        groups = [[number(row[s]) for s, group in factors.items() if group == wanted]
                  for wanted in ("Male", "Female")]
        assert [len(v) for v in groups] == [661, 183]
        zeros = [[v if math.isfinite(v) else 0.0 for v in group] for group in groups]
        groups = [[v for v in group if math.isfinite(v)] for group in groups]
        for statistic, fn in (("mean_mg_dl", statistics.mean), ("median_mg_dl", statistics.median)):
            differences[statistic] += [abs(fn(v) - float(ref)) for v, ref in zip(groups, referenced[name])]
        differences["mean_blank_zero"] += [abs(statistics.mean(v) - float(ref)) for v,ref in zip(zeros,referenced[name])]
        precision += [0.5 * 10 ** -len(s.split(".")[1]) for s in referenced[name]]
        # Mann-Whitney U score, with half credit for tied measured values.
        for key, (one,two) in [("auc",groups),("auc_blank_zero",zeros)]:
            probability = sum((x > y) + 0.5 * (x == y) for x in one for y in two) / (len(one)*len(two))
            differences[key].append(abs(max(probability, 1 - probability) - auc[name]))
    return {"groups":{"men":661,"women":183},
            "table2_mean_at_printed_precision":sum(x <= tol + 1e-12 for x,tol in zip(differences["mean_mg_dl"],precision)),
            "sensitivity_table2_mean_blank_zero_at_printed_precision":sum(x <= tol + 1e-12 for x,tol in zip(differences["mean_blank_zero"],precision)),
            "sensitivity_table2_mean_blank_zero_max_difference_mg_dl":max(differences["mean_blank_zero"]),
            "sensitivity_table3_blank_zero_auc_within_0.0005":sum(x <= .00050001 for x in differences["auc_blank_zero"]),
            "sensitivity_table3_blank_zero_auc_max_difference":max(differences["auc_blank_zero"]),
            "table2_median_within_0.05_mg_dl":sum(x <= .05000001 for x in differences["median_mg_dl"]),
            "table2_values":len(differences["mean_mg_dl"]),
            "table2_max_mean_difference_mg_dl":max(differences["mean_mg_dl"]),
            "table2_max_median_difference_mg_dl":max(differences["median_mg_dl"]),
            "table3_auc_values":len(differences["auc"]),
            "table3_auc_within_0.0005":sum(x <= .00050001 for x in differences["auc"]),
            "table3_max_auc_difference":max(differences["auc"])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step",choices=("prepare","papers","compare","donors"))
    parser.add_argument("directory",type=Path)
    args = parser.parse_args()
    if args.step == "prepare":
        prepare(args.directory)
    else:
        results = {"papers":papers, "compare":compare, "donors":donor_publication}[args.step](args.directory)
        write_stats(args.directory / (args.step + ".json"), results)


if __name__ == "__main__":
    main()
