# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare R049 arachidonic acid input for R qqman and audit the discovery results."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys
import tempfile
import unicodedata
import xml.etree.ElementTree as ET
import zipfile


GWAS = "gwas_C20_4n_6.assoc.txt"
XML = "PMC13087407.1.xml"
WORKBOOK = "mmc2.xlsx"
PINS = {
    GWAS: "afb537fe2308f17d819eac619cc679bb8a5f24483f38d2a4393319c2671df240",
    XML: "e58ec91d08302b3621f42d9746c16c98d5899787d970ceefe024c0696bebe860",
    WORKBOOK: "3de4249c0950a89b9d93c7e30dfc100cd90fee448ea29a565784d8ab05a05636",
}
ZENODO_MD5 = "b658e4e6c277b31a81cbf47402594117"
HEADER = (b"chromosome\tposition\teffect_allele\tnon-effect_allele\tsample_size\t"
          b"effect_allele_frequency\teffect_size\tstandard_error\tp_value")
TRAIT = "C20:4n-6 (arachidonic acid)"
GENOME = 5e-8
SUGGESTIVE = 1e-6
# One of the nearby genes in each Table 3 row for compact labels.
GENES = {"rs17559539": "CYP26B1", "rs1542848": "MKRN2", "rs97384": "FADS2"}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read_pinned(refs, name):
    data = (refs / name).read_bytes()
    check(hashlib.sha256(data).hexdigest() == PINS[name], f"Restore the original {name}")
    return data


def text(node):
    return " ".join(unicodedata.normalize("NFKC", "".join(node.itertext())).replace("−", "-").split())


def result(chrom, bp, ea, nea, eaf, beta, se, p):
    return dict(chr=int(chrom), bp=int(bp.replace(",", "")), ea=ea, nea=nea, eaf=float(eaf),
                beta=float(beta), se=float(se), p=float(p.replace("−", "-")))


def table3(refs):
    article = ET.fromstring(read_pinned(refs, XML))
    check("qqman" in text(article) and "Manhattan" in text(article), "Check the GWAS plotting methods")
    rows = []
    for i, tr in enumerate(article.find(".//table-wrap[@id='tbl3']").iter("tr"), 1):
        cells = tr.findall("td")
        if len(cells) != 12 or text(cells[0]) != TRAIT:
            continue
        # Numeric text precedes the superscript footnotes on the p-value.
        r = result(text(cells[2]), text(cells[3]), *map(text, cells[5:10]), cells[10].text)
        snp, genes = text(cells[1]), text(cells[4])
        check(snp in GENES and GENES[snp] in genes and r["p"] < GENOME, f"Check Table 3 row {i}")
        rows.append(dict(r, row=i, rsid=snp, genes=genes, label=snp + " " + GENES[snp]))
    check(len(rows) == 3 and {r["rsid"] for r in rows} == set(GENES), "Check the three Table 3 leads")
    return rows


def table_s5(refs):
    with zipfile.ZipFile(io.BytesIO(read_pinned(refs, WORKBOOK))) as book:
        strings = [text(s) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(book.read("xl/worksheets/sheet5.xml"))
    rows, sites, count = [], set(), 0
    for row in sheet.findall(".//{*}sheetData/{*}row"):
        fields = {}
        for cell in row.findall("{*}c"):
            raw = cell.findtext("{*}v")
            if raw is not None:
                col = re.match("[A-Z]+", cell.get("r"))[0]
                fields[col] = strings[int(raw)] if cell.get("t") == "s" else raw
        i = int(row.get("r"))
        if i <= 2 or "I" not in fields:
            continue
        check(GENOME <= float(fields["I"]) < SUGGESTIVE, f"Check Table S5 p-value on row {i}")
        sites.add((fields["B"], fields["C"]))
        count += 1
        if fields["A"] == TRAIT:
            rows.append(dict(result(*(fields[k] for k in "BCDEFGHI")), row=i))
    check((count, len(sites), len(rows)) == (302, 266, 28), "Check Table S5 association and site counts")
    return rows, dict(associations=count, distinct_positions=len(sites))


def key(row):
    return row["chr"], row["bp"], row["ea"], row["nea"]


def observed(fields, row):
    return dict(result(*(fields[j].decode("ascii") for j in (0, 1, 2, 3, 5, 6, 7, 8))),
                sample_size=int(fields[4]), row=row)


def compare(rows, candidates, rounded):
    """Compare Table 3 at printed precision and S5 to spreadsheet floating-point precision."""
    matched = 0
    for entry in rows:
        hits = candidates.get(key(entry), [])
        entry["observed"] = hits
        issues = []
        if len(hits) != 1:
            issues.append("missing" if not hits else "ambiguous")
        else:
            actual = hits[0]
            for field in ("eaf", "beta", "se", "p"):
                exp, value = entry[field], actual[field]
                if rounded:
                    # Table 3 reports two significant p digits and three decimal places elsewhere.
                    tolerance = 0.5 * 10 ** (math.floor(math.log10(exp)) - 1) if field == "p" else 0.0005
                    same = abs(value - exp) <= tolerance + math.ulp(exp)
                else:
                    same = math.isclose(value, exp, rel_tol=1e-12)
                if not same:
                    issues.append(field)
            if not (actual["p"] < GENOME if rounded else GENOME <= actual["p"] < SUGGESTIVE):
                issues.append("significance band")
        entry["differences"] = issues
        matched += not issues
    return dict(expected=len(rows), matched=matched, discrepant=len(rows) - matched)


def scan(source, output, expected):
    """Keep all plot rows in source order, storing only comparison hits and per-chromosome totals."""
    sha = hashlib.sha256()
    md5 = hashlib.md5(usedforsecurity=False)
    header = source.readline()
    sha.update(header)
    md5.update(header)
    check(header.rstrip(b"\r\n") == HEADER, f"Check the header of {GWAS}")
    output.write(b"CHR\tBP\tSNP\tP\n")
    chroms, hits = {}, {}
    n = genome = suggestive = study = ones = ties = 0
    best_p, best, previous = math.inf, None, None
    expected_sites = {(r["chr"], r["bp"]) for r in expected}
    for line in source:
        sha.update(line)
        md5.update(line)
        n += 1
        cols = line.rstrip(b"\r\n").split(b"\t")
        if len(cols) != 9:
            raise ValueError(f"Expected nine tab-separated fields on line {n+1}")
        if cols[0] == b"X":
            cols[0] = b"23"
        chrom, bp, p = int(cols[0]), int(cols[1]), float(cols[8])
        if not (1 <= chrom <= 23 and bp > 0 and 0 < p <= 1 and cols[2] and cols[3]):
            raise ValueError(f"Check chromosome, position, alleles and p on line {n+1}")
        # Repeated coordinates can represent different alleles. Never collapse or reorder them.
        site = (chrom, bp)
        ties += previous == site
        previous = site
        if chrom not in chroms:
            chroms[chrom] = dict(rows=0, min_bp=bp, max_bp=bp)
        stats = chroms[chrom]
        stats["rows"] += 1
        stats["min_bp"] = min(stats["min_bp"], bp)
        stats["max_bp"] = max(stats["max_bp"], bp)
        ones += p == 1
        if p < best_p:
            best_p, best = p, observed(cols, n + 1)
        if p < SUGGESTIVE:
            suggestive += 1
            genome += p < GENOME
            study += p < GENOME / 18
        if p < SUGGESTIVE or site in expected_sites:
            r = observed(cols, n + 1)
            hits.setdefault(key(r), []).append(r)
        output.write(b"\t".join((cols[0], cols[1], b":".join(cols[:4]), cols[8])) + b"\n")
    check(md5.hexdigest() == ZENODO_MD5 and sha.hexdigest() == PINS[GWAS],
          f"Restore {GWAS} from Zenodo 15294670 and verify the original bytes")
    check(set(chroms) == set(range(1, 24)), "Expected all autosomes and chromosome X")
    counts = dict(rows=n, genome_wide=genome, suggestive=suggestive, suggestive_only=suggestive - genome,
                  study_wide=study, p_equal_one=ones, adjacent_same_position=ties)
    return counts, chroms, hits, best


def prepare(refs, out):
    leads = table3(refs)
    suggestive, all_s5 = table_s5(refs)
    path = refs / GWAS
    check(path.stat().st_size == 443368389, f"Check the uncompressed byte count of {GWAS}")
    # Check the exact release before parsing. Recheck while scanning to catch input changes.
    with path.open("rb") as src:
        check(hashlib.file_digest(src, "sha256").hexdigest() == PINS[GWAS], f"Restore the original {GWAS}")
    if out.exists():
        raise FileExistsError(f"Use a new output directory instead of {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent, prefix=".r049-") as folder:
        dest = Path(folder)
        with path.open("rb") as src, (dest / "input.tsv").open("xb") as tsv:
            counts, chroms, hits, best = scan(src, tsv, leads + suggestive)
        comparison = dict(table3=compare(leads, hits, True), table_s5=compare(suggestive, hits, False))
        listed = {key(r) for r in leads + suggestive}
        others = [r for k, group in hits.items() if k not in listed for r in group if r["p"] < SUGGESTIVE]
        extra = [r for r in others if r["p"] >= GENOME]
        warnings = []
        for name, comparison_result in comparison.items():
            if comparison_result["discrepant"]:
                warnings.append(f"Inspect {name} differences before using the labels or comparing plots.")
        if extra:
            warnings.append("Additional suggestive-only rows found. Review unlisted_hits against Table S5.")
        with (dest / "labels.tsv").open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(("CHR", "BP", "LABEL"))
            for r in leads:
                writer.writerow((r["chr"], r["bp"], r["label"]))
        report = dict(
            status="CHECK" if warnings else "PASS", paper="R049", doi="10.1016/j.ajhg.2025.12.008",
            source="https://zenodo.org/records/15294670", zenodo_md5=ZENODO_MD5, sha256=PINS,
            trait=TRAIT, build="GRCh38", model="GEMMA Wald test with age and kinship",
            thresholds=dict(genome_wide=GENOME, suggestive=SUGGESTIVE, study_wide=GENOME / 18,
                            comparison="strictly less than", printed_study_wide=2.8e-9),
            counts=counts, chromosomes=chroms, top=best, comparison=comparison,
            table3=leads, table_s5=suggestive, table_s5_all_traits=all_s5, unlisted_hits=others,
            warnings=warnings, limitations=[
                "One main-analysis GWAS among the 36 in Zenodo. The article also mentions 38 traits.",
                "Only Table 3 leads have linked rsIDs here. SNP is a constructed CHR:BP:EA:NEA key, with X as 23.",
                "Figure 3 uses red 5e-8 and blue 1e-6 lines. Figure S4 uses a red diagonal. "
                "The article supplies no qqman version or exact plotting commands.",
                "The nearest-gene labels are abbreviated from Table 3. Multiple variants can share a position.",
                "Table 3 reports leads only, so other genome-wide hits need not be listed. "
                "The suggestive count includes genome-wide hits. Table S5 covers the suggestive-only band.",
            ])
        (dest / "study.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        dest.rename(out)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    try:
        summary = prepare(**vars(args))
        for message in summary["warnings"]:
            print("WARNING.", message, file=sys.stderr)
        print(summary["status"], summary["counts"], args.out / "study.json")
    except (OSError, ValueError, KeyError, ET.ParseError, zipfile.BadZipFile) as exc:
        parser.exit(2, f"FAIL2. {exc}\nCheck the R049 reference files and choose a new output directory.\n")
