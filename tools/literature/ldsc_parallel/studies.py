#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit Park et al. (2024), doi:10.1038/s41588-024-01933-1 (P150).

Python 3.11+, offline. Place P150.xml in --source and P150.jpg, P150.pdf,
P150.xlsx, Park.zip in its references directory. Figure readings below are
manual observations tied to exact hashes. No OCR, numerical thresholds from
pixels, execution of archived code or imputation of the study sampling matrix.
"""
import argparse
from decimal import Decimal
import hashlib
import io
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET
from zipfile import BadZipFile, ZipFile

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/"
DOI = "10.1038/s41588-024-01933-1"
PARK = "https://zenodo.org/api/records/13137680/files/sanghyeonp/Park-Nature-Genetics-2024-v1.0.0.zip/content"
PINS = {
    "P150.xml": (PMC + "PMC11549047.1.xml", 236988,
                 "4c0034dab25c088fac21ec8e9ce629d76f79665046059e36bd7053bab6777f91"),
    "P150.jpg": (PMC + "41588_2024_1933_Fig1_HTML.jpg", 146054,
                 "b8f85f861df37306dcc3190fd3bde84450ac6196657af250a2c9496ccb4706a9"),
    "P150.pdf": (PMC + "41588_2024_1933_MOESM1_ESM.pdf", 3038747,
                 "a9506af7ca27935179131173af10942f1b2fee88d56bc2138571f4941a38289c"),
    "P150.xlsx": (PMC + "41588_2024_1933_MOESM4_ESM.xlsx", 4480900,
                  "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"),
    "Park.zip": (PARK, 215453, "9c81062257056ee03d9f4af22e5e87288d9b725c890b39b8394cfbbab97c4e66"),
}
# Fig. 1a, strict upper triangle by row, in the displayed order.
# The study already reversed HDL. Do not change its sign a second time.
LABELS = ("BMI", "WC", "FG", "T2D", "HTN", "HDL_reversed", "TG")
UPPER = (
    (901, 302, 549, 354, 413, 345),
    (288, 597, 347, 465, 413),
    (646, 221, 230, 192),
    (433, 489, 524),
    (271, 267),
    (647,),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def read_sources(root):
    data = {}
    for name, (url, size, sha) in PINS.items():
        path = (root if name == "P150.xml" else root / "references") / name
        with path.open("rb") as stream:
            raw = stream.read(size + 1)
        require(len(raw) == size and digest(raw) == sha, f"Wrong bytes for {name}. Restore {url}")
        data[name] = raw
    return data


def article(raw):
    root = ET.fromstring(raw)
    ids = {x.get("pub-id-type"): x.text for x in root.findall("./front/article-meta/article-id")}
    require(ids["pmcid"] == "PMC11549047" and ids["doi"] == DOI, "Article identifiers disagree")
    paragraphs = root.findall(".//body//p")
    checks = {}
    for index, terms in [(8, ["0.73", "three factors", "70.2%"]),
                         (58, ["Genomic SEM", "0.0.5", "sampling covariance", "last factor"]),
                         (59, ["factanal", "4.0.5", "Promax"])]:
        text = " ".join("".join(paragraphs[index - 1].itertext()).split())
        require(all(t in text for t in terms), f"Unexpected article paragraph {index}")
        checks[str(index)] = digest(text.encode("utf-8"))
    return dict(body_paragraph_sha256=checks, reported_kmo="0.73", retained_factors=3,
                genomic_sem="0.0.5", subsequent_efa="R stats 4.0.5 factanal with promax rotation",
                three_factor_variance_percent="70.2")


def matrix():
    n = len(LABELS)
    s = [[float(i == j) for j in range(n)] for i in range(n)]
    require(len(UPPER) == n - 1, "Missing figure row")
    for i, row in enumerate(UPPER):
        require(len(row) == n - i - 1, "Incorrect upper triangle")
        for j, value in enumerate(row, i + 1):
            s[i][j] = s[j][i] = value / 1000
    lines = ["\t".join(("id", *LABELS))]
    for name, row in zip(LABELS, s):
        lines.append("\t".join([name] + [f"{v:.3f}" for v in row]))
    return s, ("\n".join(lines) + "\n").encode("ascii")


def kmo(s):
    """KMO from the rounded correlations using squared off-diagonal partial correlations."""
    n = len(s)
    a = [row + [float(i == j) for j in range(n)] for i, row in enumerate(s)]
    for j in range(n):
        pivot = max(range(j, n), key=lambda i: abs(a[i][j]))
        a[j], a[pivot] = a[pivot], a[j]
        require(abs(a[j][j]) > 1e-12, "Singular correlation matrix")
        a[j] = [x / a[j][j] for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    inv = [row[n:] for row in a]
    pairs = [(i, j) for i in range(n) for j in range(i)]
    corr = math.fsum(s[i][j] ** 2 for i, j in pairs)
    partial = math.fsum(inv[i][j] ** 2 / (inv[i][i] * inv[j][j]) for i, j in pairs)
    value = corr / (corr + partial)
    require(abs(value - 0.722684328108402) < 1e-12, "Unexpected KMO for Fig. 1a")
    return value


def workbook(raw, observed_kmo):
    with ZipFile(io.BytesIO(raw)) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        st = next(s for s in sheets if s.get("name") == "ST.5")
        relid = st.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        rels = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        sheet = next(x.get("Target") for x in rels if x.get("Id") == relid)
        page = ET.fromstring(book.read("xl/" + sheet))
        strings = ["".join(x.itertext()) for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    cells = {}
    for c in page.iterfind(".//{*}c"):
        v = c.findtext("{*}v")
        if v is not None:
            cells[c.get("r")] = strings[int(v)] if c.get("t") == "s" else v
    order = "Overall BMI WC HDL TG FG T2D HTN".split()
    results = {}
    for row, cohort in [(5, "MetS"), (9, "MetS_noUKB")]:
        require([cells[f"{col}{row-1}"] for col in "BCDEFGHI"] == order
                and cells[f"A{row}"] == "MSA", f"Unexpected ST.5 header above row {row}")
        results[cohort] = dict(zip(order, [cells[f"{col}{row}"] for col in "BCDEFGHI"]))
    overall = Decimal(results["MetS"]["Overall"])
    require(overall == Decimal("0.72343593319994803") and
            Decimal(results["MetS_noUKB"]["Overall"]) == Decimal("0.775594680196247"),
            "Unexpected KMO value in ST.5")
    return dict(sheet="ST.5", cells=["B5:I5", "B9:I9"], msa=results,
                main_text_kmo="0.73", table_kmo_rounded_to_hundredths=str(round(overall, 2)),
                calculated_on_printed_correlations=observed_kmo,
                warning="The table rounds to 0.72. Preserve the article's 0.73 separately. "
                        "Rounded Fig. 1a correlations yield a third estimate. ST.5 contains KMO only.")


def park(raw):
    prefix = "sanghyeonp-Park-Nature-Genetics-2024-95df362/multivariate_GWAS/3_prior_EFA/parallel_analysis/"
    with ZipFile(io.BytesIO(raw)) as z:
        r = z.read(prefix + "exc.parallel_analysis.R")
        sh = z.read(prefix + "parallel_analysis.sh")
        require(not any(n.lower().endswith((".rdata", ".rda", ".rds")) for n in z.namelist()),
                "Check archived R inputs")
    require(digest(r) == "85172282ce552ac8f5ab5868c7e4be4377d7df7cddef9458ddaaa5a7f75a2c87"
            and digest(sh) == "1977aab33ea7db464ba874c7497591a4a8656f6d349036b49bf8458055f27121",
            "Park source version changed")
    names = re.findall(r"^NAME=(\w+)", sh.decode(), re.M)
    require(names == ["MetS", "MetS_noUKB"] and
            all(f"{name}_ldscout.RData" in sh.decode() for name in names), "Unexpected cohort names")
    code = r.decode().splitlines()
    flags = re.sub(r"\s+", "", "".join(code[402:411]))
    require(flags == 'paLDSC(S_Stand=ldscout$S_Stand,V_Stand=ldscout$V_Stand,'
                     'r=1000,p=.95,diag=T,fa=T,fm="minres",save.pdf=T)', "Check Park arguments")
    for i, term in [(54, "nfactors <- 1"), (68, "Sigma=V_Stand"), (102, "diag(V_Stand)"),
                    (135, "nearPD(S_Stand"), (146, "Sigma=V_Stand"), (151, "SMC = FALSE"),
                    (164, "min(which("), (166, "nfactPAfa <- 1"), (180, "Sigma=Vd_stand"),
                    (280, "Difference in FA Eigenvalues"), (302, "diagonalized FA")]:
        require(term in code[i - 1], f"Check Park source line {i}")
    return dict(doi="10.5281/zenodo.13137680", version="v1.0.0", archive_prefix=prefix,
                script="exc.parallel_analysis.R", script_sha256=digest(r), wrapper="parallel_analysis.sh",
                wrapper_sha256=digest(sh), cohorts=names, inputs=["S_Stand", "V_Stand"],
                lines=[403, 411], r=1000, p=0.95, diag=True, fa=True, fm="minres", nfactors=1,
                save_pdf=True, seed_specified="set.seed(" in r.decode(), archived_rdata=False,
                method="PCA and FA each use full and diagonalized noise. FA applies nearPD and "
                       "one-factor minres. The later promax EFA is separate.",
                selection="The article describes the last exceedance. The script stops before the "
                          "first strictly smaller observed value, with a fallback of 1 for FA "
                          "when no crossing occurs.")


def check(source):
    data = read_sources(source)
    s, tsv = matrix()
    report = dict(
        paper_id="P150", doi=DOI, pmcid="PMC11549047", pmid="39349817",
        script_sha256=digest(Path(__file__).read_bytes()),
        sources={name: dict(url=url, bytes=size, sha256=sha) for name, (url, size, sha) in PINS.items()},
        article=article(data["P150.xml"]), park=park(data["Park.zip"]),
        kmo=workbook(data["P150.xlsx"], kmo(s)),
        matrix_sha256=digest(tsv), labels=LABELS,
        fig1a=dict(manual_reading=True, cohort="MetS", correlations=21, decimal_places=3,
                   note="Upper triangle mirrored with unit diagonal. The figure shows heritabilities "
                        "on the diagonal and SE below. HDL is already reverse-coded."),
        scree_plots=dict(manual_reading=True, percentile=95, branch="FA with full sampling covariance",
                         basis="The axis title matches Park line 280. Only the dashed factor count "
                               "was read from the raster images. Exact thresholds are unavailable.",
                         figures=[dict(figure=2, pdf_page=24, printed_page=23, cohort="MetS", retained=3),
                                  dict(figure=15, pdf_page=53, printed_page=52,
                                       cohort="MetS_noUKB", retained=3)]),
        study_null_replicated=False,
        warning="Observed-only rounded matrix. Missing original S_Stand, V_Stand and random draws. "
                "Skip study simulation until the paired matrices are available. Never reconstruct V "
                "from standard errors or claim the published three-factor decision from PCA alone.")
    return report, tsv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--matrix", required=True, type=Path)
    args = parser.parse_args()
    if args.out.resolve() == args.matrix.resolve() or any(
            p.exists() or p.is_symlink() or not p.parent.is_dir() for p in [args.out, args.matrix]):
        parser.exit(2, "FAIL2. Supply two distinct new files inside existing output directories.\n")
    try:
        report, matrix_bytes = check(args.source)
        with args.matrix.open("xb") as stream:
            stream.write(matrix_bytes)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(report, stream, indent=2)
            stream.write("\n")
        print("WARNING.", report["warning"], file=sys.stderr)
        print("WARNING.", report["kmo"]["warning"], file=sys.stderr)
    except FileNotFoundError as e:
        parser.exit(3, f"SKIP3. Restore the pinned study files and retry with new outputs. {e}\n")
    except (ValueError, KeyError, IndexError, OSError, StopIteration, BadZipFile, ET.ParseError) as e:
        parser.exit(2, f"FAIL2. {e}. Check the source hashes and retry with two new output files.\n")


if __name__ == "__main__":
    main()
