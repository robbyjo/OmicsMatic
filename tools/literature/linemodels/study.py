# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare Fu et al. R051 sex-specific GENESIS estimates and Table S9 benchmarks.

Requires Python 3.11+, pypdf and the sibling genesism2/study.py.
The X and autosomal data are separate analyses. S9 probabilities are never
used to estimate any heritability or to select the traits in the analysis.
"""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path
import re
import runpy
import sys
import xml.etree.ElementTree as ET
from zipfile import BadZipFile


GENESIS = Path(__file__).resolve().parents[1] / "genesism2" / "study.py"
PDF = "mmc1.pdf"
PDF_SHA256 = "b8a2d006888ef1cf889f852b10dd1f0b68397d85998063f2058126cf2188d9f5"
INPUT_FIELDS = ("TRAIT", "FEMALE", "FEMALE_SE", "MALE", "MALE_SE", "REGION")
BENCHMARK_FIELDS = ("TRAIT", "REGION", "F_XCI", "E_XCI", "N_XCI")
REGIONS = {"chrX": "X", "autosomes": "autosome"}
WARNINGS = [
    "The XCI methods say 34 traits. Table S9 lists 35 UKB traits and three FinnGen "
    "entries per region. Figure 2 also reports 35 traits with nonzero X heritability "
    "in both sexes. No undocumented 34-trait selection was inferred.",
    "Use separate X and autosome fits. The three FinnGen entries repeat UKB trait "
    "names in another cohort. The public files alone do not establish which observations "
    "were used to optimize the scales.",
    "h2.tsv uses Table S3 percentages divided by 100. Published estimates and standard "
    "errors have limited precision. h2-product.tsv is a sensitivity input with UKB h² "
    "recalculated as M × π × σ² from S4/S5. It retains S3 standard errors and all "
    "FinnGen S3 values because S4/S5 only cover UKB.",
    "Table S9 reports probabilities to four decimal places. Keep printed zeros and "
    "rounding differences. Apply the strict >0.80 criterion in Figure 4 to unrounded fits."
]


def check(condition, message):
    if not condition:
        raise ValueError(message)


def identifier(trait, cohort):
    check(cohort in ("UKB", "FinnGen") and trait and ":" not in trait,
          "Check the S3 or S9 cohort and trait identifier")
    return trait if cohort == "UKB" else "FinnGen:" + trait


def read_s9(payload, pypdf):
    check(sha256(payload).hexdigest() == PDF_SHA256, "Restore the pinned R051 supplemental PDF")
    reader = pypdf.PdfReader(BytesIO(payload))
    check(len(reader.pages) == 54, "Check supplemental PDF page count")
    rows, groups = {}, {}
    for page in (46, 47):
        lines = [" ".join(s.split()) for s in reader.pages[page - 1].extract_text().splitlines() if s.strip()]
        if page == 46:
            header = "trait data pp.F.XCI pp.E.XCI pp.N.XCI group chr.type"
            check(lines[0].startswith("Table S9.") and header in lines, "Check S9 header on PDF page 46")
            lines = lines[lines.index(header) + 1:]
        check(len(lines) == (42 if page == 46 else 34), f"Check S9 row count on PDF page {page}")
        for line in lines:
            trait, cohort, f, e, n, group, chromosome = line.split()
            key = (identifier(trait, cohort), REGIONS[chromosome])
            check(key not in rows, f"Repeated S9 entry for {key}")
            check(all(re.fullmatch(r"0\.[0-9]{4}|1\.0000", v) for v in (f, e, n)),
                  f"Check S9 probabilities for {key}")
            probabilities = [float(v) for v in (f, e, n)]
            check(abs(sum(probabilities) - 1) <= 0.00015, f"Check S9 probability sum for {key}")
            names = ("F-XCI", "E-XCI", "N-XCI")
            label = next((name for name, pp in zip(names, probabilities) if pp > 0.80), "uncategorized")
            check(group == label, f"Check S9 label for {key}")
            rows[key] = (f, e, n)
            groups[key] = label
    return rows, groups


def inputs(refs, genesis):
    """Screen with S3 FDRs, independently of the reported posterior assignments."""
    article = ET.fromstring(genesis["pinned"](refs, genesis["XML"]))
    paras = [" ".join("".join(p.itertext()).split()) for p in article.iter("p")]
    check(any("34 traits" in p and "line.models.optimize()" in p and "0.999" in p
              for p in paras), "Check the XCI analysis methods")
    check(any("35 traits with non-zero hX2 in both sexes" in p for p in paras),
          "Check the nonzero heritability count")
    check(any("probability >0.80" in p and "Table S9" in p for p in paras),
          "Check the XCI assignment threshold")
    # Reuse the R051 workbook cross-checks for all 48 UKB traits and both sexes.
    estimates = genesis["extract"](refs)
    products = {(r["trait"], r["region"], r["sex"]): r["h2_product"] for r in estimates}
    _, s3, _, _ = genesis["tables"](genesis["pinned"](refs, genesis["XLSX"]))
    for cols in ("EFHIJ", "OPRST"):
        check([s3[5][c] for c in cols] == ["%h2_x", "%h2_x_se", "h2_x_fdr", "%h2_a", "%h2_a_se"],
              "Check S3 sex-specific GENESIS columns")
    original, sensitivity, selected, excluded = {}, {}, {}, {}
    for i, cells in s3.items():
        if i < 6:
            continue
        cohort = cells["B"]
        trait = identifier(cells["A"], cohort)
        check(trait not in selected and trait not in excluded, f"Repeated S3 entry for {trait}")
        female, male = float(cells["H"]), float(cells["R"])
        check(0 <= female <= 1 and 0 <= male <= 1, f"Invalid S3 FDR for {trait}")
        source = dict(s3_row=i, cohort=cohort, female_x_fdr=female, male_x_fdr=male)
        if max(female, male) >= 0.05:
            excluded[trait] = source
            continue
        selected[trait] = source
        for region, cols in (("X", "EFOP"), ("autosome", "IJST")):
            key = (trait, region)
            values = tuple(float(cells[col]) / 100 for col in cols)
            check(all(math.isfinite(v) and v > 0 for v in values), f"Invalid S3 h² or SE for {key}")
            original[key] = values
            if cohort == "UKB":
                sensitivity[key] = (products[*key, "female"], values[1], products[*key, "male"], values[3])
            else:
                sensitivity[key] = values
    check(len(selected) == 38 and len(excluded) == 13 and
          {t for t in selected if t.startswith("FinnGen:")} ==
          {"FinnGen:height", "FinnGen:BMI", "FinnGen:weight"}, "Check the S3 screening set")
    return original, sensitivity, selected, excluded


def prepare(refs, pypdf):
    genesis = runpy.run_path(str(GENESIS))
    original, sensitivity, selected, excluded = inputs(refs, genesis)
    published, groups = read_s9((refs / PDF).read_bytes(), pypdf)
    check(original.keys() == published.keys(), "S9 and the S3 two-sex FDR screen differ")
    report = dict(
        status="PASS", scope="R051 source extraction and published benchmark verification only",
        doi=genesis["DOI"], sha256={**genesis["SHA"], PDF: PDF_SHA256},
        genesis_extractor_sha256=sha256(GENESIS.read_bytes()).hexdigest(),
        pypdf=pypdf.__version__, s9_pdf_pages=[46, 47], methods_traits=34,
        traits_per_region=len(selected), cohorts_per_region=dict(UKB=35, FinnGen=3),
        source_rows=len(selected) + len(excluded), published_rows=len(published),
        published_probabilities=len(published)*3, probability_decimals=4,
        selection="Table S3 columns H and R both below 0.05. Exact set agreement with S9.",
        selected=selected, excluded=excluded,
        published_groups={region: dict(Counter(v for (_, r), v in groups.items() if r == region))
                          for region in REGIONS.values()},
        ordering="Table S9 within each region, X first. UKB IDs are unprefixed.",
        warnings=WARNINGS)
    # Use the same order in all outputs so cohort-specific duplicates stay aligned.
    tables = {"published.tsv": (BENCHMARK_FIELDS, [(*key, *v) for key, v in published.items()])}
    for name, data in (("h2.tsv", original), ("h2-product.tsv", sensitivity)):
        tables[name] = (INPUT_FIELDS, [(trait, *data[trait, region], region) for trait, region in published])
    return report, tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        import pypdf
    except ImportError:
        parser.exit(3, "SKIP3. Install pypdf (validated with 6.21.4) in the active Python "
                       "environment when permitted. Skip the comparison if installation is unavailable.\n")
    try:
        check(not args.out.exists(), "Use a new output directory")
        report, tables = prepare(args.refs, pypdf)
        args.out.mkdir()
        for name, (header, rows) in tables.items():
            with (args.out / name).open("x", encoding="utf8", newline="") as dest:
                writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
                writer.writerow(header)
                writer.writerows(rows)
        with (args.out / "study.json").open("x", encoding="utf8") as dest:
            json.dump(report, dest, indent=2, allow_nan=False, ensure_ascii=False)
            dest.write("\n")
        print("Checked 38 cohort-specific trait entries per region and 228 S9 probabilities.")
        for warning in WARNINGS:
            print("WARNING. " + warning, file=sys.stderr)
    except FileNotFoundError as ex:
        parser.exit(3, f"SKIP3. {ex}\nSupply the original XML, workbook, supplemental PDF and "
                       "sibling genesism2/study.py. Check the output parent directory.\n")
    except (KeyError, OSError, IndexError, ValueError, csv.Error, ET.ParseError, BadZipFile,
            pypdf.errors.PdfReadError) as ex:
        parser.exit(2, f"FAIL2. {ex}\nCheck the pinned sources, pypdf version and output path. "
                       "Use a new directory and discard incomplete results.\n")


if __name__ == "__main__":
    main()
