# SPDX-License-Identifier: GPL-3.0-or-later
'''Check published LDSC summaries, not genome-wide fits.

Run with Python 3.10+ and --out NEW.json. Use --inputs DIR with original
filenames to run offline. Otherwise read the three pinned PMC files in memory.
'''
import argparse
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

# Worksheet numbers are specific to the pinned OOXML packages.
SOURCES = {
    "P035": ("PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx", 3271298,
             "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765",
             2, "Suppl. Table 1"),
    "P131": ("PMC13553304.1/41588_2026_2735_MOESM4_ESM.xlsx", 736795,
             "b2aae2080cfc9cdbde50f786d41b94e98c6f2bb09b531d75efb10af83a7152f0",
             2, "ST1"),
    "P150": ("PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx", 4480900,
             "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506",
             5, "ST.4"),
}


def require(test, message):
    if not test:
        raise ValueError(message)


def workbook(study, inputs):
    path, size, digest, number, sheet = SOURCES[study]
    url = "https://pmc-oa-opendata.s3.amazonaws.com/" + path
    if inputs is None:
        stream = urllib.request.urlopen(url, timeout=60)
    else:
        stream = (inputs / Path(path).name).open("rb")
    with stream:
        content = stream.read(size + 1)
    require(len(content) == size and hashlib.sha256(content).hexdigest() == digest,
            f"{study} workbook changed. Restore the pinned file from {url}")
    with zipfile.ZipFile(io.BytesIO(content)) as archive:
        names = ET.fromstring(archive.read("xl/workbook.xml")).findall(".//{*}sheet")
        require(names[number - 1].get("name") == sheet, f"{study} worksheet mismatch")
        shared = ["".join(x.itertext()) for x in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        page = ET.fromstring(archive.read(f"xl/worksheets/sheet{number}.xml"))
        values = {}
        for cell in page.iterfind(".//{*}c"):
            raw = cell.findtext("{*}v")
            if raw:
                values[cell.get("r")] = shared[int(raw)] if cell.get("t") == "s" else raw
    return dict(url=url, bytes=size, sha256=digest, sheet=sheet), values


def numeric(raw):
    value = float(raw)
    require(math.isfinite(value), f"Nonfinite field {raw!r}")
    return value


def estimate(text):
    match = re.fullmatch(r"(-?[0-9.]+) \(([0-9.]+)\)", text)
    require(match, f"Expected estimate (SE), got {text!r}")
    v, se = map(numeric, match.groups())
    require(se > 0, "Nonpositive standard error")
    return v, se


def overlaps(reported, endpoints, tolerance):
    return min(endpoints) <= reported + tolerance and max(endpoints) >= reported - tolerance


def psychiatric(cells):
    labels = "AN OCD TS SCZ BIP ASD ADHD PTSD MD ANX CUD AUD NIC OUD".split()
    cols = "BCDEFGHIJKLMNO"
    matrices = []
    for first in (4, 20, 36):
        require([cells[f"{c}{first - 1}"] for c in cols] == labels and
                [cells[f"A{i}"] for i in range(first, first + 14)] == labels,
                f"P035 trait order differs at row {first}")
        rows = [[cells[f"{c}{i}"] for c in cols] for i in range(first, first + 14)]
        require(rows == [list(col) for col in zip(*rows)], f"Asymmetry at row {first}")
        matrices.append(rows)
    s, rg, intercept = matrices
    h2 = [estimate(s[i][i])[0] for i in range(14)]
    require(min(h2) > 0 and all(numeric(rg[i][i]) == 1 for i in range(14)), "Invalid diagonal")
    for row in intercept:
        for v in row:
            numeric(v)
    # Propagate half a unit at three decimals through every corner of
    # Sij / sqrt(Sii * Sjj). Do not treat a bound as a point estimate.
    delta = 0.0005
    errors, censored = [], []
    for i, j in itertools.combinations(range(14), 2):
        r = estimate(rg[i][j])[0]
        if s[i][j].startswith("<"):
            require((labels[i], labels[j], s[i][j]) == ("ASD", "AUD", "< .001 (0.006)"),
                    "Unexpected covariance bound")
            censored.append(dict(pair=[labels[i], labels[j]], field=s[i][j]))
            continue
        cov = estimate(s[i][j])[0]
        endpoints = [(cov + a) / math.sqrt((h2[i] + b) * (h2[j] + c))
                     for a, b, c in itertools.product((-delta, delta), repeat=3)]
        require(overlaps(r, endpoints, delta), f"Correlation outside rounding bounds at {i}, {j}")
        errors.append(abs(r - cov / math.sqrt(h2[i] * h2[j])))
    require(len(errors) == 90 and len(censored) == 1, "Missing P035 pairs")
    return dict(trait_order=labels, symmetric_panels=["B4:O17", "B20:O33", "B36:O49"],
                numeric_correlations_checked=len(errors), half_unit=delta,
                max_abs_rg_difference_from_rounded_S=max(errors), censored=censored,
                scope="Liability S, genetic correlation and intercept summaries. "
                      "Table 8 mixes samples across triangles and is excluded. "
                      "Reported marginal SEs cannot provide off-diagonal sampling covariances.")


def depression(cells):
    # The Methods describe thresholds 4 and 7. Only the >7 branch is
    # identified by this sheet, and screening uses the reported H and K.
    require("greater than 7" in cells["A1"] and "g_cov P" in cells["K2"], "Unknown P131 screen")
    total = range(3, 32)
    n = sum(numeric(cells[f"H{i}"]) > 7 for i in total)
    require(n == 19, "Unexpected P131 denominator")
    cutoff = 0.05 / n
    keep, low, nonsig, differences, z_check = [], [], [], [], []
    for i in total:
        name = cells[f"B{i}"]
        h, se, z, cov, cov_se, p = [numeric(cells[c + str(i)]) for c in "FGHIJK"]
        require(se > 0 and cov_se > 0 and 0 <= p <= 1, f"Invalid fields at row {i}")
        if z <= 7:
            low.append(name)
            reason = "Below hsnp Z threshold"
        elif p >= cutoff:
            nonsig.append(name)
            reason = "No significant correlation with MDD"
        else:
            keep.append(name)
            reason = "NA"
        require(reason == cells[f"M{i}"], f"Reported exclusion differs at row {i}")
        require((reason == "NA") == (cells[f"L{i}"] != "NA"), f"P131 rg status at row {i}")
        require((z > 7 and p < 0.05 / len(total)) == (reason == "NA"),
                f"All-traits cutoff changes the decision at row {i}")
        z2 = h / se
        p2 = math.erfc(abs(cov / cov_se) / math.sqrt(2))
        if abs(z2 - z) > 1:
            z_check.append(dict(trait=name, row=i, reported_z=z, h2_over_se=z2))
        if (z2 > 7 and p2 < cutoff) != (reason == "NA"):
            differences.append(name)
    require(len(set(keep + low + nonsig)) == 29, "Duplicate P131 trait")
    require([entry["trait"] for entry in z_check] == ["PSC", "PSV", "T1D"], "P131 Z diagnostics")
    return dict(screen="ST1 H > 7 then K < 0.05 / count(H > 7)", traits=len(total),
                denominator=n, cutoff=cutoff, retained=keep, low_z=low, nonsignificant=nonsig,
                abs_z_difference_over_one=z_check, changed_decisions_from_rounded_inputs=differences,
                scope="Use the supplied Z and P values. Rounded h2, covariance and SE columns "
                      "do not exactly recover them. An absolute Z difference above one is a "
                      "diagnostic flag only. The stricter 0.05/29 denominator gives the same "
                      "decisions in this table.")


def metabolic(cells):
    require("UKB-included" in cells["A3"] and "UKB-excluded" in cells["A12"], "Panel order")
    require(cells["C14"] == "Identical to panel A", "Unknown fasting glucose source")
    labels = ["BMI", "FG", "HDL", "HTN", "TG", "T2D", "WC"]
    delta = 0.00005
    bounds, errors, se_errors, snps = [], [], [], []
    for first in (5, 13):
        for i, name in enumerate(labels, first):
            require(cells[f"B{i}"] == name, f"P150 trait order at row {i}")
            if i == 14:
                continue
            n = int(cells[f"C{i}"])
            snps.append(n)
            h = estimate(cells[f"D{i}"])[0]
            x = numeric(cells[f"F{i}"]) - 1
            intercept, se = estimate(cells[f"G{i}"])
            require(n > 0 and h > 0 and x > delta, f"Invalid P150 diagnostic at row {i}")
            raw = cells[f"H{i}"]
            if raw == "< 0":
                require(intercept + delta < 1, f"Unexpected ratio sign at row {i}")
                bounds.append(f"H{i}")
                continue
            ratio, ratio_se = estimate(raw)
            for numerator, given, stats in ((intercept - 1, ratio, errors), (se, ratio_se, se_errors)):
                edges = [(numerator + a) / (x + b) for a, b in itertools.product((-delta, delta), repeat=2)]
                require(overlaps(given, edges, delta), f"Ratio or SE outside rounding bounds at row {i}")
                stats.append(abs(numerator / x - given))
    require(len(errors) == 7 and len(bounds) == 6, "Missing P150 diagnostics")
    return dict(traits_per_panel=labels, distinct_rows=len(snps), snp_range=[min(snps), max(snps)],
                repeated_row="C14 refers to row 6", numeric_ratio_and_se_checks=len(errors),
                ratio_sign_only=bounds, half_unit=delta, max_abs_ratio_difference=max(errors),
                max_abs_se_difference=max(se_errors),
                scope="Two UKB inclusion panels. Check (intercept - 1)/(mean chi-square - 1) "
                      "and SE using the same denominator. No covariance matrix or KMO test inferred.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    study = "output"
    try:
        results = {}
        for study, check in (("P035", psychiatric), ("P131", depression), ("P150", metabolic)):
            metadata, cells = workbook(study, args.inputs)
            results[study] = {**metadata, **check(cells)}
        study = "output"
        report = dict(studies=results, script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      limit="Published table consistency only. The original GWAS, LD panels and "
                            "joint sampling covariance are required for study replication.")
        data = json.dumps(report, indent=2, allow_nan=False) + "\n"
        with args.out.open("x", encoding="utf-8", newline="\n") as handle:
            handle.write(data)
    except OSError as ex:
        if study != "output":
            parser.exit(3, f"WARNING SKIP3 {study}: {ex}. Supply pinned workbooks with --inputs DIR "
                           "and rerun to a new --out path. No complete study check.\n")
        parser.exit(2, f"ERROR FAIL2: {ex}. Supply a writable new --out path.\n")
    except (ValueError, KeyError, IndexError, ET.ParseError, zipfile.BadZipFile) as ex:
        parser.exit(2, f"ERROR FAIL2 {study}: {ex}. Check the pinned inputs and sheet layout.\n")
    print("WARNING P131. Check reported Z for PSC, PSV and T1D against the source before reuse.")
    print("Verified published summaries for P035, P131 and P150. No original study fits.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
