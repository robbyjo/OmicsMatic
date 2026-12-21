"""Check published P088 DCM aggregate effect sizes without individual-level data."""
import hashlib
import io
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET

import openpyxl


XML = "eca555c862aaec7bb1047da71824b51aa744f6bebf8361a3f1f598c6c8db5827"
BOOK = "a106f94415b4ca34de14c57dae7cd15d16b1f414c1ced530d20aa2a18ff8490f"
AOU = ("Population", "European ancestry", "African ancestry", "Admixed American ancestry")
AUMC = ("All", "European ancestry", "Female genetic sex", "Male genetic sex",
        "Female genetic sex (European ancestry)", "Male genetic sex (European ancestry)",
        "Genotype positive vs Controls", "Genotype positive vs Controls (European ancestry)",
        "Genotype negative vs Controls", "Genotype negative vs Controls (European ancestry)")


def check(condition, message):
    if not condition:
        raise ValueError("Review P088 evidence. " + message)


def pinned(refs, name, digest):
    raw = (Path(refs) / name).read_bytes()
    check(hashlib.sha256(raw).hexdigest() == digest, "Restore the original " + name)
    return raw


def text(node):
    return " ".join("".join(node.itertext()).split())


def half_step(value, digits):
    """Half the last unit at a specified number of significant figures."""
    return 0.5 * 10 ** (math.floor(math.log10(abs(value))) + 1 - digits)


def compare(data, aou, row, stats):
    """Propagate publication precision on beta and SE through each derived quantity."""
    b, se, p, odds = data[5:9]
    check(b > 0 and se > 0 and 0 < p <= 1 and odds > 0, "Invalid logistic result")
    db, ds = 5e-8, 5e-8 if aou else 5e-9
    where = ("ST31" if aou else "ST32") + "!" + str(row)

    def bound(key, estimate, lo, hi, reported, rounding):
        gap = abs(estimate - reported)
        check(lo <= reported + rounding and hi >= reported - rounding,
              f"{where} {key} outside rounding bounds")
        if gap > rounding:
            stats["requires_input_rounding"].append(f"{where} {key}")
        stats["max_abs_error"][key] = max(stats["max_abs_error"].get(key, 0), gap)

    # Two-sided normal Wald test. Do not compute 1 - CDF in extreme tails.
    def tail(z):
        return math.erfc(z / math.sqrt(2))

    prediction = tail(b / se)
    bound("p", prediction, tail((b + db) / (se - ds)), tail((b - db) / (se + ds)),
          p, half_step(p, 2 if aou else 7))
    stats["max_relative_p_error"] = max(stats["max_relative_p_error"], abs(prediction / p - 1))
    bound("odds", math.exp(b), math.exp(b - db), math.exp(b + db), odds, 0.005 if aou else 5e-7)
    if not aou:
        check(data[9] <= odds <= data[10], "Inverted odds interval at " + where)
        for key, z, reported in (("lower", -1.96, data[9]), ("upper", 1.96, data[10])):
            center, delta = b + z * se, db + abs(z) * ds
            bound(key, math.exp(center), math.exp(center - delta), math.exp(center + delta), reported, 5e-7)

    start = 9 if aou else 11
    for j in (start, start + 2):
        match = re.fullmatch(r"([0-9.]+) \[([0-9.]+); ([0-9.]+)\]", data[j])
        check(match, "AUC display at " + where)
        auc, low, high = map(float, match.groups())
        check(0 <= low <= auc <= high <= 1 and 0 <= data[j+1] <= 1, "Discrimination at " + where)
    stats["rows"] += 1


def audit_sheet(ws, aou):
    sheet = dict(enumerate(ws.values, 1))
    headers = (3,) if aou else (4, 18)
    for j in headers:
        h = sheet[j]
        check(h[:5] == ("Group", "Outcome", "N", "N cases", "PRS")
              and h[5] == ("Beta per SD" if aou else "Beta")
              and h[6:9] == ("SE", "P-value", "OR per SD"), "Unexpected columns in " + ws.title)
        if not aou:
            check(h[9:11] == ("OR CI LB", "OR CI UB"), "Check odds interval columns")
    note = sheet[12 if aou else 29][0]
    adjustment = ("age, age^2, sex, and ancestral principal components 1-10" if aou
                  else "sex and ancestral principal components 1-10")
    check(adjustment in note, "Review adjustment covariates")
    check("standardized PRS as only predictor" in note, "Review univariate AUC")
    groups = AOU if aou else AUMC
    blocks = ((4, "GWAS"), (8, "MTAG")) if aou else ((5, "MTAG"), (19, "GWAS"))
    counts, conflicts = {}, []
    stats = dict(rows=0, max_abs_error={}, max_relative_p_error=0.0, requires_input_rounding=[])
    for start, model in blocks:
        if not aou:
            check(sheet[start-2][0] == model + "-DCM", "Amsterdam model heading changed")
        for pos, name in enumerate(groups, start):
            data = sheet[pos]
            check(data[:2] == (name, "NI-DCM" if aou else "DCM"), "Group order or outcome changed")
            n, cases = data[2:4]
            check(0 < cases < n and int(n) == n and int(cases) == cases, "Invalid counts")
            pair = (int(cases), int(n - cases))
            check(counts.setdefault(name, pair) == pair, "Different strata counts between blocks")
            expected = model + "-DCM PRScs (excl " + ("MGB)" if aou else "AUMC)")
            if data[4] != expected:
                check(not aou and data[4] == "MTAG-DCM PRScs (excl AUMC)", "Unexpected PRS label")
                conflicts.append(pos)
            compare(data, aou, pos, stats)
    check(conflicts == ([] if aou else list(range(19, 29))), "Resolve changed PRS labels")
    check(sum(isinstance(row[5], (int, float)) for row in sheet.values()) == stats["rows"],
          "Review number of numeric associations")
    stats.update(label_conflict_rows=conflicts, strata=len(groups),
                 checks_auc_ci_and_auprc=2 * stats["rows"], odds_limits=0 if aou else 2 * stats["rows"])
    return stats, [counts[k] for k in groups]


def audit(refs):
    """Return aggregate consistency checks only. No model fit can be recovered from these tables."""
    xml = ET.fromstring(pinned(refs, "P088.xml", XML))
    doi = xml.findtext('.//article-id[@pub-id-type="doi"]')
    check(doi == "10.1038/s41588-024-01975-5", "Wrong article")
    body = text(xml)
    for phrase in ("omitting MGB", "omitted the Amsterdam cohort", "first ten ancestral principal components",
                   "standardized them to mean 0 and unit variance", "0.00625", "0.005", "non-European ancestry",
                   "uncertain rare genotype", "general control group", "rare variant status as predictor",
                   "genotype-positive cases (n = 193)", "genotype-negative cases (n = 294)",
                   "before or concurrently with the initial event", "ClinGen strong/definitive"):
        check(phrase in body, "Recheck methods for " + phrase)
    figs = {f.findtext("label"): text(f) for f in xml.iter("fig")}
    eight, nine = (figs["Extended Data Fig. " + i] for i in ("8", "9"))
    check("Supplementary Table 32" in eight, "Check Extended Data Fig. 8 citation")
    check(all(s in nine for s in ("three tertiles", "second tertile of PRS", "first tertile of PRS",
                                  "95% confidence intervals", "without rare variants")),
          "Review carrier and tertile contrast definitions")
    workbook = openpyxl.load_workbook(io.BytesIO(pinned(refs, "P088.xlsx", BOOK)),
                                      read_only=True, data_only=True)
    try:
        st31, us = audit_sheet(workbook["ST31 AllofUs PRS DCM"], True)
        st32, am = audit_sheet(workbook["ST32 AUMC PRS DCM"], False)
    finally:
        workbook.close()
    for i, (cases, controls) in enumerate(us):
        counts = f"{cases:,} cases and {controls:,} controls"
        check(counts in eight and (i > 1 or counts in nine), "Cohort counts differ across displays")
    for i in (0, 1):
        check(tuple(x + y for x, y in zip(am[2+2*i], am[3+2*i])) == am[i], "Sex counts differ")
        check(am[6+i][1] == am[8+i][1] == am[i][1], "Check general controls in case subsets")
    check(sum(us[0]) == 182701, "Unexpected All of Us sample count")
    check(am[0] == (978, 7207) and am[1] == (783, 6978) and (am[6][0], am[8][0]) == (193, 294),
          "Review Amsterdam case and control counts")
    return {
        "doi": doi, "ST31": st31, "ST32": st32,
        "rounding": ("Compatible ranges propagate half a last unit on input beta (7 decimal places), "
                     "SE (7 or 8 decimal places), P (2 or 7 significant digits) and odds (2 or 6 decimal "
                     "places) for ST31 and ST32 respectively. Bounds are marginal checks per quantity."),
        "comparisons": ("Normal two-sided Wald P and exp(beta) per SD. The 40 ST32 odds limits match "
                        "exp(beta +/- 1.96 SE) within rounding. ST31 reports AUC intervals only."),
        "sample_counts": {
            "aou_cases": us[0][0], "aou_controls": us[0][1],
            "aou_outside_three_strata": sum(us[0]) - sum(map(sum, us[1:])),
            "aumc_cases": am[0][0], "aumc_controls": am[0][1],
            "aumc_cases_outside_positive_and_negative": am[0][0] - am[6][0] - am[8][0],
            "aumc_european_cases_outside_positive_and_negative": am[1][0] - am[7][0] - am[9][0],
        },
        "policies": {
            "aou": ("Omit MGB from discovery. Adjust NI-DCM models for age, age squared, sex and PC1–10. "
                    "Primary threshold 0.05/8. ED Fig. 8 confirms eligible case and control counts."),
            "aumc": ("Omit Amsterdam from discovery. Adjust for sex and PC1–10. Primary threshold 0.05/10. "
                     "Compare positive and negative cases separately against general controls. Exclude uncertain "
                     "cases from the genotype contrasts. Within classified cases, linear regression uses PRS "
                     "as outcome, with variant status, sex and PC1–10 as predictors."),
            "ed9": ("All of Us and European subset, carrier by PRS tertile. Noncarriers in the middle "
                    "tertile are the left reference, noncarriers in the lowest tertile the right reference."),
            "separate_hf_analysis": ("For AF, hypertension and MI exclude earlier or same-day systolic HF. "
                                     "ClinGen strong/definitive DCM genes define the separate P/LP analysis."),
        },
        "discrepancies": [
            "ST32 A17 says GWAS-DCM but E19:E28 all name MTAG-DCM. Keep both attributions unresolved.",
            "The Amsterdam methods name a non-European analysis. ST32 has no separate non-European row.",
            "ED Fig. 8 cites ST32 for All of Us. ST31 contains the corresponding strata and sample counts.",
        ],
        "limits": ("Aggregate consistency only. AUC bounds and AUPRC were range-checked. Individual "
                   "predictions, fit details, interval algorithm for AUC, tertile cutpoints and the joint "
                   "rare-variant estimates in ED Fig. 9 are not verified."),
    }
