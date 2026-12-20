#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent R004 checks for the public GWAS transform and printed forest rows.

Place GCST90205183.h.tsv.gz and Endometriosis_fGWAS4_plot_results_R.ipynb
in DIR. Run prepare DIR, then the packaged prepare-gwas on the gzip file and
forest on DIR/forest.tsv. Run verify DIR GWAS_RESULT_DIR FOREST_RESULT_DIR
REPORT.json. Only the public harmonised release and the saved R head() are
checked. The historical liftOver, enrichment fit and full FDR family are unknown.
"""

import argparse
import csv
import gzip
import hashlib
import json
import platform
from decimal import Decimal
from pathlib import Path
from xml.etree import ElementTree as ET


RELEASE = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
           "GCST90205001-GCST90206000/GCST90205183/harmonised/")
REPO = ("https://raw.githubusercontent.com/ventolab/HECA-Human-Endometrial-Cell-Atlas/"
        "244c282c20c3efd53707e3eb9f58bbd1cbd56ad7/Endometriosis_fGWAS/")
GWAS = "GCST90205183.h.tsv.gz"
CORRECTED = "GCST90205183_buildGRCh38_corrected.tsv"
BOOK = "Endometriosis_fGWAS4_plot_results_R.ipynb"
BOOK_SHA256 = "6c6f5badbe2f3f64d3ec9954caaef7bfa8d2af081ac58f17503582e1ed4d5170"
GWAS_MD5 = "b5a0ce654a6e738b056048aee4296a4a"
GWAS_SHA256 = "83aae9a1ac888fdbbddd12bdbf9caec01962fbbf95327309d0e56da28583e8ce"
# n_mapped from each chromosome's bin 37450 in the public Tabix index.
MAPPED = (641993, 701588, 593901, 609078, 530451, 550332, 485943, 464391,
          359291, 422525, 413437, 400898, 309668, 273223, 236928, 258742,
          218230, 239879, 183880, 188870, 115432, 113513)
SOURCE_HEADER = (b"chromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error"
                 b"\teffect_allele_frequency\tp_value\tvariant_id\thm_coordinate_conversion\thm_code\trsid")
OUTPUT_HEADER = b"hm_chrom\thm_pos\thm_pos\thm_other_allele\thm_effect_allele\thm_beta\tstandard_error"
FOREST = ["celltype", "logOR", "CI_lower95", "CI_upper95", "P.value", "FDR"]
EXTRA = ["significant", "lineage", "colors", "label", "interval_color"]


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path, check_md5=False):
    sha = hashlib.sha256()
    if check_md5:
        md5 = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(block)
            if check_md5:
                md5.update(block)
    if check_md5:
        require(md5.hexdigest() == GWAS_MD5, "GWAS Catalog MD5 mismatch")
    return sha.hexdigest()


def printed_rows(directory, report):
    """Read the saved R text representation without executing any notebook code."""
    path, notebook = directory / GWAS, directory / BOOK
    require(path.stat().st_size == 165797641, "Unexpected harmonised GWAS size")
    require(digest(path, check_md5=True) == GWAS_SHA256, "GWAS SHA-256 mismatch")
    require(digest(notebook) == BOOK_SHA256, "Unexpected notebook revision")
    report["sources"] = {
        GWAS: dict(url=RELEASE + GWAS, md5=GWAS_MD5, sha256=GWAS_SHA256),
        GWAS + ".tbi": dict(url=RELEASE + GWAS + ".tbi", md5="a9a0122cc85c71a6b37f5e7801b237c0"),
        BOOK: dict(url=REPO + BOOK, sha256=BOOK_SHA256, cell=1),
        "transformation": dict(url=REPO + "Endometriosis_fGWAS2_prepare_summary.ipynb",
                               sha256="acfa5861d5da426127bc3bec651f35a24bfd0dfa93ff93881706d59680a0990b",
                               cell=6),
    }
    cell = json.loads(notebook.read_text(encoding="utf-8"))["cells"][1]
    text, = [out["data"]["text/plain"] for out in cell["outputs"]
             if "text/plain" in out.get("data", {})]
    lines = [line.split() for line in "".join(text).strip().splitlines()]
    require(len(lines) == 14 and lines[0] == FOREST and lines[7] == ["significant"],
            "Unexpected saved R table")
    rows = lines[1:7]
    require([r[0] for r in rows] == ["24", "39", "3", "52", "25", "51"]
            and all(len(r) == 7 for r in rows), "Unexpected forest row identities")
    require(lines[8:] == [[r[0], "no"] for r in rows], "Unexpected printed significance labels")
    report["printed_row_ids"] = [int(r[0]) for r in rows]
    return [r[1:] for r in rows]


def forest_input(rows):
    return "".join("\t".join(row) + "\n" for row in [FOREST, *rows]).encode("utf-8")


def check_gwas(directory, output, report):
    """The release is sorted. Compare consecutive records to enforce stable ties."""
    dest = output / CORRECTED
    info = report["gwas"] = dict(rows_checked=0, chromosome_counts=[0] * 22)
    counts = info["chromosome_counts"]
    previous = (0, 0)
    ties = dropped = numeric_reformats = n = 0
    with gzip.open(directory / GWAS, "rb") as source, dest.open("rb", buffering=1048576) as result:
        require(source.readline().rstrip(b"\r\n") == SOURCE_HEADER, "Unexpected source columns")
        require(result.readline().rstrip(b"\r\n") == OUTPUT_HEADER, "Incorrect corrected header")
        read = result.readline
        for line in source:
            chrom, pos, effect, other, beta, se, _ = line.split(b"\t", 6)
            if b"_" in chrom:
                dropped += 1
                continue
            current = (int(chrom), int(pos))
            if current < previous:
                raise ValueError(f"GWAS release is out of order at eligible row {n + 1}")
            if current == previous:
                ties += 1
            previous = current
            counts[current[0] - 1] += 1
            got = read().rstrip(b"\r\n").split(b"\t")
            if len(got) != 7 or got[:5] != [chrom, pos, pos, other, effect]:
                raise ValueError(f"Coordinates, allele order or row order differ at row {n + 1}: {current}")
            if got[5] != beta or got[6] != se:
                if float(got[5]) != float(beta) or float(got[6]) != float(se):
                    raise ValueError(f"Beta or standard error differs at row {n + 1}: {current}")
                numeric_reformats += 1
            n += 1
        require(read() == b"", "Additional GWAS output rows")
    info.update(rows_checked=n, source_sorted=True, equal_coordinate_pairs=ties,
                stable_order=True, underscore_exclusions=dropped, numeric_reformats=numeric_reformats,
                output_sha256=digest(dest))
    require(tuple(counts) == MAPPED and n == 8312193 and dropped == 0,
            "Harmonised row counts disagree with the official Tabix index")


def check_forest(directory, output, rows, report):
    original, table, plot = directory / "forest.tsv", output / "forest.tsv", output / "forest.svg"
    require(original.read_bytes() == forest_input(rows), "Modified notebook input")
    rows = sorted((r for r in rows if r[0] not in ("Immune_Myeloid", "Immune_Lymphoid")),
                  key=lambda row: Decimal(row[2]))
    with table.open("r", encoding="utf-8", newline="") as f:
        header, *observed = csv.reader(f, delimiter="\t", strict=True)
    require(header == FOREST + EXTRA and len(observed) == len(rows) == 6, "Unexpected forest table")
    negative_below_cutoff = 0
    labels = []
    for want, got in zip(rows, observed):
        name = want[0]
        require(got[0] == name and list(map(Decimal, got[1:6])) == list(map(Decimal, want[1:6])),
                "Published estimate, CI, P, FDR or ordering mismatch for " + name)
        require(Decimal(want[1]) < 0, "Expected a negative reported effect")
        negative_below_cutoff += Decimal(want[5]) < Decimal("0.05")
        lineage = "Mesenchymal" if name == "ePV_1a" else "Immune"
        label = name.replace("_", " ")
        labels.append(label)
        require(got[6:] == ["no", lineage, "#0a0a0a", label, "#bababa"],
                "Wrong significance, lineage, color or display label for " + name)
    require(negative_below_cutoff == 5, "Unexpected number of low FDR negative effects")
    svg = ET.parse(plot).getroot()
    text = ["".join(e.itertext()).strip() for e in svg.iter() if e.tag.rsplit("}", 1)[-1] == "text"]
    require(svg.tag.rsplit("}", 1)[-1] == "svg" and all(text.count(label) == 1 for label in labels),
            "Missing or repeated forest labels")
    require(any("partial panel" in t.lower() for t in text), "SVG lacks the partial-panel warning")
    report["forest"] = dict(rows_checked=len(rows), cell_types=[r[0] for r in rows], negative_effects=6,
                            negative_fdr_below_005=negative_below_cutoff, significant=0,
                            input_sha256=digest(original), table_sha256=digest(table), svg_sha256=digest(plot),
                            scope="Six saved rows only. No positive effects or excluded immune groups in head().")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="stage", required=True)
    commands.add_parser("prepare").add_argument("directory", type=Path)
    verify = commands.add_parser("verify")
    for arg in ("directory", "gwas_result_dir", "forest_result_dir", "report"):
        verify.add_argument(arg, type=Path)
    args = parser.parse_args()
    report = dict(status="FAIL", python=platform.python_version(), verifier_sha256=digest(Path(__file__)))
    if args.stage == "prepare":
        rows = printed_rows(args.directory, report)
        with (args.directory / "forest.tsv").open("xb") as f:
            f.write(forest_input(rows))
        print(json.dumps(report["sources"][GWAS]))
        return
    require(not args.report.exists(), "Refusing to overwrite an existing comparison")
    try:
        rows = printed_rows(args.directory, report)
        check_forest(args.directory, args.forest_result_dir, rows, report)
        check_gwas(args.directory, args.gwas_result_dir, report)
        report["status"] = "PASS"
    except Exception as exc:
        report["error"] = str(exc)
        raise
    finally:
        with args.report.open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
    print(json.dumps(report["gwas"]))


if __name__ == "__main__":
    main()
