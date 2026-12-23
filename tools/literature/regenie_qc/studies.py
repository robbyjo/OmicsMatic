# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the P250 and R038 methods and P250's released supplementary GWAS tables.

These are checks on reported data. The workbook contains selected associations,
not the entire set of imputed variants or a participant-level genotype matrix.
"""
from collections import Counter, defaultdict
import csv
import hashlib
from itertools import pairwise, product
import math
from pathlib import Path
import xml.etree.ElementTree as ET

from openpyxl import load_workbook


SHA256 = {
    "P250.xml": "eb9935faa515e738af21fb78f2131f9be0ded5b408354b2cd9481a7d55e08a2a",
    "R038.xml": "0dd1c7f36bf36c0050b32ae3ee93d2e370b65f7f577503ceca74f7c1360aa96a",
    "P250.xlsx": "bb33c6227e3a7766682496d0343ba324932db479b0a140ac844a02bb3d704b52",
}
COHORTS = {"known", "L0", "L1", "L2", "L3"}
COLUMNS = ("ICD10 #CHROM GENPOS.38 cohort description NCASE NCONTROL GENPOS ID ALLELE0 "
           "ALLELE1 A1FREQ INFO N TEST BETA SE CHISQ LOG10P EXTRA p closest_gene band label "
           "tabix finngen.p finngen.beta finngen.af rsids finngen.ref finngen.alt "
           "finngen.beta.align chrom_pos_ref_alt annotation").split()


def require(ok, reason):
    if not ok:
        raise ValueError("GWAS study check failed. " + reason)


def methods(path, doi, evidence):
    tree = ET.parse(path)
    require(tree.findtext("front/article-meta/article-id[@pub-id-type='doi']") == doi, path.name)
    paragraphs = [" ".join("".join(p.itertext()).split()) for p in tree.findall("body//p")]
    for index, snippets in evidence.items():
        for snippet in snippets:
            require(snippet in paragraphs[index], f"{path.name} paragraph {index} missing {snippet!r}")


def articles(inputs):
    methods(inputs / "P250.xml", "10.1038/s41588-024-01898-1", {
        31: ("20 ICD10 codes", "Supplementary Table 9b"),
        35: ("14 ICD10 codes", "release 11", "93.10% (n = 81)", "94.81% (n = 73)",
             "167 MILTON putative novel", "38.92% (n = 65)", "same direction of effect"),
        77: ("20 binary phenotypes", "four AUC-specific and five training case-specific bins",
             "time-agnostic, EUR ancestry models", "Supplementary Table 15", "UKB Field 22828",
             "baseline and L0–L3 MILTON cohorts", "REGENIE (v.3.1)", "UKB field 22000",
             "(MAF) > 0.01", "(MAC) > 100", "missing genotype fail rate < 1%",
             "P Hardy–Weinberg > 1 × 10−15", "For step 2", "INFO score > 0.7",
             "minimum MAC of 400", "approximate Firth regression"),
        78: ("P < 5 × 10−8", "2-Mb region", "GRCh37"),
    })
    methods(inputs / "R038.xml", "10.1038/s41586-025-09720-6", {
        61: ("500,999 LD-pruned common variants", "both WGS and imputed datasets", "5 × 10−9"),
        66: ("MAF > 0.01%", "hardcalls genotyping missingness rate less than 0.1",
             "sample missingness <0.05", "INFO score greater than 0.3",
             "Hardy–Weinberg Equilibrium test P > 10−8", "35,152,666 variants for HRC + UK10K",
             "35,657,593 for TOPMed", "34 quantitative and binary phenotypes",
             "leave-one-chromosome-out predictions derived from the step 1 computed on WGS data"),
    })


def sheet(book, name, header_row, columns):
    rows = book[name].iter_rows(min_row=header_row, values_only=True)
    header = next(rows)
    require(list(header) == columns, f"unexpected column names in Table {name}")
    for number, values in enumerate(rows, header_row + 1):
        yield number, dict(zip(header, values, strict=True))


def selection(book):
    traits = {}
    bins = defaultdict(list)
    auc_bins = list(pairwise([.6, .7, .8, .9, 1.]))
    case_bins = list(pairwise([100., 1000., 2000., 5000., 10000., 112023.]))
    columns = ("ICD10_CODE time_model chapter binned_AUC binned_cases F1 AUC Sensitivity Specificity "
               "Precision AveragePrecision n_features train_size train_cases").split()
    for number, r in sheet(book, "15", 3, columns):
        code = r["ICD10_CODE"]
        require(code not in traits and r["time_model"] == "time_agnostic" and r["n_features"] == 67,
                f"unexpected model or duplicate code at Table 15 row {number}")
        require(0 < r["train_cases"] < r["train_size"] and all(0 <= r[k] <= 1 for k in columns[5:11]),
                f"invalid training values for {code}")
        for intervals, value, label in ((auc_bins, "AUC", "binned_AUC"),
                                        (case_bins, "train_cases", "binned_cases")):
            expected = [f"({lo}, {hi}]" for lo, hi in intervals if lo < r[value] <= hi]
            require(expected == [r[label]], f"bin membership mismatch for {code} and {value}")
        bins[r["binned_AUC"], r["binned_cases"]].append(code)
        traits[code] = r
    require(list(traits) == "F42 I62 Z47 K56 R00 C95 C92 J841 I61 I80 N17 E13 K72 I69 J44 G59 I12 E16 E14 E11".split(),
            "Table 15 phenotype roster changed")
    grid = {(f"({a}, {b}]", f"({x}, {y}]") for (a, b), (x, y) in product(auc_bins, case_bins)}
    require(grid - set(bins) == {("(0.8, 0.9]", "(5000.0, 10000.0]")}
            and {k: v for k, v in bins.items() if len(v) > 1} ==
            {("(0.7, 0.8]", "(2000.0, 5000.0]"): ["J841", "I61"]}, "unexpected Table 15 grid")
    for _, r in sheet(book, "20", 3, ["coding", "meaning"]):
        code = r["coding"]
        if code in traits:
            require("description" not in traits[code], f"duplicate description for {code}")
            traits[code]["description"] = r["meaning"]
    require(all(r.get("description") for r in traits.values()), "missing Table 20 description")
    return traits


def associations(book, traits):
    """Retain source rows when the same UKB test maps to several FinnGen results."""
    tests, sites = {}, {}
    indices, cohorts = defaultdict(list), defaultdict(set)
    source_rows = Counter()
    mapped, supported = defaultdict(set), defaultdict(set)
    mapped_traits = set()
    # These columns can differ for the same UKB test only because of the FinnGen join.
    ukb = COLUMNS[:COLUMNS.index("tabix")] + ["chrom_pos_ref_alt", "annotation"]
    for number, r in sheet(book, "9_b", 4, COLUMNS):
        code, marker, group = r["ICD10"], r["ID"], r["cohort"]
        require(code in traits and r["description"] == traits[code]["description"],
                f"unexpected Table 9b diagnosis at row {number}")
        require(group in COHORTS and r["TEST"] == "ADD" and r["EXTRA"] in (None, ""),
                f"unexpected cohort, test or failure at row {number}")
        require(0 < r["A1FREQ"] < 1 and 0 < r["INFO"] <= 1 and r["SE"] > 0 and
                0 < r["p"] <= 1 and math.isfinite(r["BETA"]) and 1 <= r["#CHROM"] <= 23 and
                r["N"] == (416061 if r["#CHROM"] == 23 else 416517),
                f"invalid Table 9b fields at row {number}")
        require((r["p"] < 5e-8) == (r["LOG10P"] > -math.log10(5e-8)),
                f"reported significance differs at row {number}")
        pair = code, marker
        key = code, marker, group
        fields = {k: r[k] for k in ukb}
        require(tests.setdefault(key, fields) == fields, f"discordant UKB test {key} at row {number}")
        site = tuple(r[k] for k in ("#CHROM", "GENPOS", "GENPOS.38", "ALLELE0", "ALLELE1", "A1FREQ", "INFO", "N"))
        require(sites.setdefault(marker, site) == site, f"discordant variant {marker} at row {number}")
        indices[key].append(number)
        source_rows[code] += 1
        cohorts[pair].add(group)
        if r["finngen.p"] is not None:
            mapped_traits.add(code)
            annotation = r["annotation"]
            mapped[annotation].add(pair)
            aligned = r["finngen.beta.align"]
            if r["finngen.p"] < .05 and aligned is not None and r["BETA"] * aligned > 0:
                supported[annotation].add(pair)

    require((source_rows.total(), len(tests), len(cohorts), len(sites)) == (3540, 3270, 654, 545),
            "Table 9b roster changed")
    require(set(source_rows) == set(traits) and all(s == COHORTS for s in cohorts.values()),
            "incomplete cohort coverage")
    require(all(min(tests[code, marker, g]["p"] for g in COHORTS) < 5e-8 for code, marker in cohorts),
            "expected at least one significant cohort per reported trait and locus")
    validation = {}
    for label, n, hits, percentage in (("baseline", 87, 81, 93.10), ("known binary", 77, 73, 94.81),
                                       ("putative novel", 167, 65, 38.92)):
        require(len(mapped_traits) == 14 and len(mapped[label]) == n and len(supported[label]) == hits
                and round(100 * hits / n, 2) == percentage, f"FinnGen validation changed for {label}")
        validation[label] = {"mapped": n, "supported": hits, "percent": percentage}

    def flag(value):
        return "YES" if value else "NO"

    variants = []
    for (code, marker, group), r in tests.items():
        # Printed frequencies support only a diploid estimate. NCASE and NCONTROL
        # describe the cohort and do not give the tested allele number on X.
        af = r["A1FREQ"]
        mac = 2 * r["N"] * min(af, 1 - af) if r["#CHROM"] != 23 else None
        variants.append(dict(ICD10=code, COHORT=group, CHROM=r["#CHROM"], GENPOS=r["GENPOS"],
                             GENPOS_38=r["GENPOS.38"], ID=marker, ALLELE0=r["ALLELE0"], ALLELE1=r["ALLELE1"],
                             A1FREQ=af, INFO=r["INFO"], N=r["N"], MAC_APPROX="NA" if mac is None else mac,
                             INFO_GT_0_7=flag(r["INFO"] > .7), MAC_APPROX_GE_400="NA" if mac is None else flag(mac >= 400),
                             SINGLE_BASE=flag(len(r["ALLELE0"]) == len(r["ALLELE1"]) == 1),
                             SOURCE_ROWS=",".join(map(str, indices[code, marker, group]))))
    require(all(r["INFO_GT_0_7"] == "YES" and r["MAC_APPROX_GE_400"] != "NO" for r in variants),
            "unexpected imputation quality or estimated autosomal MAC")
    minimum_info = min(r["INFO"] for r in variants)
    minimum_mac = min(r["MAC_APPROX"] for r in variants if r["CHROM"] != 23)
    x_tests = sum(r["CHROM"] == 23 for r in variants)
    nonsnvs = len({r["ID"] for r in variants if r["SINGLE_BASE"] == "NO"})
    require(minimum_info == .712658 and math.isclose(minimum_mac, 415.683966, abs_tol=1e-8)
            and x_tests == 65 and nonsnvs == 100, "Table 9b imputation summaries changed")
    counts = Counter(code for code, _ in cohorts)
    audit = [dict(ICD10=code, DESCRIPTION=r["description"], TIME_MODEL=r["time_model"], AUC=r["AUC"],
                  AUC_BIN=r["binned_AUC"], TRAIN_CASES=r["train_cases"], CASE_BIN=r["binned_cases"],
                  TRAIN_SIZE=r["train_size"], N_FEATURES=r["n_features"], TABLE_9B_ROWS=source_rows[code],
                  DISTINCT_MARKERS=counts[code], UKB_TESTS=counts[code] * len(COHORTS))
             for code, r in traits.items()]
    metrics = dict(source_rows=source_rows.total(), unique_tests=len(tests), distinct_markers=len(sites),
                   trait_marker_pairs=len(cohorts), minimum_info=minimum_info, x_tests=x_tests,
                   minimum_autosomal_mac_approx=minimum_mac, non_single_base_markers=nonsnvs,
                   finngen_mapped_traits=len(mapped_traits), finngen_validation=validation)
    return audit, variants, metrics


def write_table(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def check_studies(inputs: Path, check: Path) -> dict:
    for filename, expected in SHA256.items():
        with (inputs / filename).open("rb") as stream:
            require(hashlib.file_digest(stream, "sha256").hexdigest() == expected, f"restore {filename}")
    articles(inputs)
    book = load_workbook(inputs / "P250.xlsx", read_only=True, data_only=True)
    try:
        audit, variants, metrics = associations(book, selection(book))
    finally:
        book.close()
    write_table(check / "study-audit.tsv", audit)
    write_table(check / "study-variants.tsv", variants)
    return dict(paper_ids=["P250", "R038"], rows=len(audit), study_regressions_reproduced=False,
                thresholds={"P250": {"info_gt": .7, "mac_ge": 400},
                            "R038": {"info_gt": .3, "maf_gt": .0001, "hardcall_missing_lt": .1,
                                     "sample_missing_lt": .05, "hwe_p_gt": 1e-8}},
                r038_post_qc={"HRC+UK10K": 35152666, "TOPMed": 35657593}, **metrics,
                caveats=[
                    "These are selected published results. The pre-QC variant universes and individual data are unavailable.",
                    "P250 Table 15 has 19 occupied cells. J841 and I61 share a cell. The (0.8, 0.9] AUC and "
                    "(5000, 10000] training-case cell is empty. Training counts differ from GWAS counts.",
                    "P250 Table 9b includes multi-base alleles despite the SNP wording. Repeated UKB test rows retain "
                    "their Excel row numbers. FinnGen support uses any mapping with P < 0.05 and same aligned direction "
                    "per annotated code and marker among pairs with available FinnGen P.",
                    "Autosomal MAC estimates use rounded A1FREQ and test N. Exact MAC and X allele numbers are unknown.",
                    "Neither study identifies the exact INFO calculation sample set. R038 reports hard-call and sample "
                    "missingness separately and reuses WGS step-1 predictions across imputation panels.",
                ])
