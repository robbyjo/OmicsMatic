#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check R035 ST3, ST19 and ST28 against the original OOXML with Python 3.11+.

The optional plasma PP4 and odds thresholds are user choices. The primary tissue
criteria apply to a separate table. Never combine these two decision rules.
"""
import argparse
from collections import Counter
import csv
from decimal import Decimal, InvalidOperation, ROUND_HALF_EVEN, localcontext
import hashlib
import json
from pathlib import Path
import posixpath
import subprocess
import sys
from tempfile import TemporaryDirectory
from xml.etree import ElementTree as ET
import zipfile


WORKBOOK = "57a57ed7dad78efd60f002868f2b97a035bc10c546effe91ab4554c350761713"
SHEET = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
REL = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
COLUMNS = [*"ABCDEFGHIJKLMNOPQRSTUVWXYZ", "AA", "AB"]
SIGNALS = ["Signal Identifier", "Loci", " Signal within loci", "Osteoarthritis phenotype", "Variant",
           "Chromosomal region of locus", "is_index", "Variant known/new", "Locus known/new",
           "Known locus with new variant(s)", "rsid", "EA", "NEA", "EAF", "BETA", "SE", "P", "OR",
           "OR_L95", "OR_U95", "NCASES", "NCONTROLS", "Most severe consequence", "Direction", "HetISq",
           "HetChiSq", "HetDf", "HetPVal"]
LINKS = ("ROW PROTEIN SIGNAL ST3_ROW ST3_SIGNAL PHENOTYPE ST3_PHENOTYPE LOCUS ST3_LOCUS OA_SNP ST3_RSID "
         "OA_ALLELES ST3_ALLELES ORIENTATION CAVEAT").split()
PLASMA = ["OA phenotype", "Locus_id", "OA variant", "pos_build38", "EA/NEA", "OR_OA", "P_OA",
          "effect pQTL", "P_pQTL", "Protein", "Olink_id", "pQTL variant", "EA/NEA", "OR_OA",
          "P_OA", "effect pQTL", "P_pQTL", "PP3", "PP4", "r2", "Signal Identifier"]
TISSUES = ["Loci", "Loci subgroup", "LocusMin", "LocusMax", "Phenotype", "indep.gwas.snp", "qtl",
           "geneID", "geneName1", "genename2", "N_credset", "lead.SNP", "rsID", "PP4", "SNP.PP4",
           "GWASLeadVarInCredset", "NVarInCredset"]
SOURCE = ("ROW PHENOTYPE LOCUS OA_SNP POS38 OA_ALLELES OA_OR OA_P OA_PQTL_EFFECT OA_PQTL_P "
          "PROTEIN OLINK PQTL_SNP PQTL_ALLELES PQTL_OA_OR PQTL_OA_P PQTL_EFFECT PQTL_P PP3 PP4 R2 SIGNAL").split()
REPORTED = "ID GROUP PP3 PP4 SUM EXCESS H4_SHARE H4_OVER_H3 DOMINANT DECISION".split()
GROUPS = "GROUP N H4_DOMINANT H3_DOMINANT TIES PASS FAIL UNSCORED".split()


class Unavailable(Exception):
    pass


def require(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def worksheet(book, name, header, last, fields):
    # Resolve named sheets via workbook relationships, independent of physical sheet order.
    wb = ET.fromstring(book.read("xl/workbook.xml"))
    rels = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
    rid, = [s.attrib[REL] for s in wb.iter(SHEET+"sheet") if s.get("name") == name]
    target, = [r.attrib["Target"] for r in rels if r.get("Id") == rid]
    sheet = ET.fromstring(book.read(posixpath.join("xl", target).lstrip("/")))
    strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
    shared = ["".join(t.text or "" for t in s.iter(SHEET+"t")) for s in strings]
    columns = COLUMNS[:len(fields)]
    rows = {}
    for row in sheet.iter(SHEET+"row"):
        i = int(row.attrib["r"])
        if not header <= i <= last:
            continue
        cells = dict.fromkeys(columns, "")
        for cell in row.findall(SHEET+"c"):
            value = cell.findtext(SHEET+"v")
            if value is None:
                continue
            col = cell.attrib["r"].removesuffix(str(i))
            require(col in cells and cells[col] == "", f"Unexpected cell in {name}!{col}{i}")
            cells[col] = shared[int(value)] if cell.get("t") == "s" else value
        rows[i] = cells
    require(list(rows) == list(range(header, last+1)), f"Unexpected row numbers in {name}")
    require(list(rows.pop(header).values()) == fields, f"Wrong headers in {name}")
    if name == "ST28":
        # Only ST28 phenotype labels are sparse runs. No filling of missing tissue cells.
        for i, raw in rows.items():
            if not raw["A"]:
                raw["A"] = rows[i-1]["A"]
    return rows


def read_table(folder, file, header):
    path = folder / file
    require(path.is_file(), f"Missing output {file}")
    with path.open(encoding="utf8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(next(rows, None) == header, f"Unexpected header in {file}")
        return [dict(zip(header, row, strict=True)) for row in rows]


def check_source(sheet, index, raw, row, fields):
    require(row["ROW"] == str(index), f"Source order changed at {sheet} row {index}")
    for col, field in zip(raw, fields, strict=True):
        require(row[field] == raw[col], f"Original token differs at {sheet}!{col}{index}")


def divide(a, b):
    if not b:
        return "Inf" if a else "NA"
    with localcontext() as ctx:
        ctx.prec, ctx.rounding = 34, ROUND_HALF_EVEN
        return a / b


def verify_plasma(folder, rows, scenario):
    source = read_table(folder, "source.tsv", SOURCE)
    reported = read_table(folder, "reported.tsv", REPORTED)
    grouped = read_table(folder, "groups.tsv", GROUPS)
    require(len(source) == len(reported) == len(rows), "Wrong number of ST28 rows")
    expected = {}
    totals = Counter()
    for (i, raw), original, result in zip(rows.items(), source, reported, strict=True):
        check_source("ST28", i, raw, original, SOURCE[1:])
        a, b = Decimal(raw["R"]), Decimal(raw["S"])
        total = a + b
        winner = "H4" if b > a else "H3" if a > b else "TIE"
        decision = "UNSCORED"
        if scenario:
            decision = "PASS" if b > Decimal("0.8") and b > 5*a else "FAIL"
        for field, value in {"ID": f"ST28:{i}", "GROUP": raw["U"],
                             "DOMINANT": winner, "DECISION": decision}.items():
            require(result[field] == value, f"Incorrect {field} at ST28 row {i}")
        for field, value in {"PP3": a, "PP4": b, "SUM": total, "EXCESS": max(Decimal(0), total-1),
                             "H4_SHARE": divide(b, total), "H4_OVER_H3": divide(b, a)}.items():
            actual = result[field] if isinstance(value, str) else Decimal(result[field])
            require(actual == value, f"Incorrect {field} at ST28 row {i}")
        counts = expected.setdefault(raw["U"], Counter())
        counts["N"] += 1
        counts["TIES" if winner == "TIE" else winner+"_DOMINANT"] += 1
        counts[decision] += 1
        totals[decision] += 1
    require([r["GROUP"] for r in grouped] == list(expected), "Missing, repeated or reordered signal IDs")
    for row in grouped:
        for field in GROUPS[1:]:
            require(row[field] == str(expected[row["GROUP"]][field]), f"Wrong group {field} count")
    return dict(passed=totals["PASS"], failed=totals["FAIL"], unscored=totals["UNSCORED"],
                sha256={file: sha(folder/file) for file in ("source.tsv", "reported.tsv", "groups.tsv")})


def verify_links(folder, plasma, signals):
    actual = read_table(folder, "signal-links.tsv", LINKS)
    require(len(actual) == len(plasma), "Wrong number of ST28 to ST3 links")
    lookup = {raw["A"]: (i, raw) for i, raw in signals.items()}
    require(len(lookup) == len(signals) == 962 and "" not in lookup, "Invalid ST3 signal identifiers")
    joined = set()
    directions = {}
    for (i, raw), result in zip(plasma.items(), actual, strict=True):
        require(raw["U"].startswith("Signal."), f"Unexpected signal prefix at ST28 row {i}")
        key = "Signal"+raw["U"].removeprefix("Signal.")
        require(key in lookup, f"No ST3 match at ST28 row {i}")
        j, hit = lookup[key]
        joined.add(j)
        # ST3 EA and NEA are distinct from the reference/alternate pair encoded in the identifier.
        alleles = hit["L"]+"/"+hit["M"]
        if raw["E"] == alleles:
            directions[i] = "SAME"
        elif raw["E"] == hit["M"]+"/"+hit["L"]:
            directions[i] = "SWAPPED"
        else:
            raise ValueError(f"Incompatible alleles at ST28 row {i} and ST3 row {j}")
        expected = (str(i), raw["J"], raw["U"], str(j), hit["A"], raw["A"], hit["D"], raw["B"],
                    hit["B"], raw["C"], hit["K"], raw["E"], alleles, directions[i])
        for name, value in zip(LINKS[:-1], expected, strict=True):
            require(result[name] == value, f"Wrong {name} in ST28 row {i} link to ST3 row {j}")
    counts = Counter(directions.values())
    require(len(joined) == 17 and counts == {"SAME": 14, "SWAPPED": 6}, "Unexpected link totals")
    require(plasma[14]["U"] == plasma[16]["U"] and directions[14] != directions[16],
            "Expected opposite allele orders for the shared ST28 signal at rows 14 and 16")
    return dict(st3_rows=len(lookup), rows=len(actual), distinct_signals=len(joined),
                same=counts["SAME"], swapped=counts["SWAPPED"], sha256=sha(folder/"signal-links.tsv"))


def verify_tissues(folder, rows):
    header = ["ROW", *TISSUES, "SUGGESTIVE", "ROBUST", "REASON"]
    actual = read_table(folder, "tissues.tsv", header)
    require(len(actual) == len(rows), "Wrong number of ST19 rows")
    reasons = Counter()
    suggestive = robust = 0
    for (i, raw), result in zip(rows.items(), actual, strict=True):
        check_source("ST19", i, raw, result, TISSUES)
        above = float(raw["N"]) > 0.8
        lead = raw["P"] == "1"
        overlap = Decimal(raw["Q"]) >= 1
        strong = above and (lead or overlap)
        reason = ("PP4_AT_OR_BELOW_0.8" if not above else "BOTH" if lead and overlap
                  else "LEAD_ONLY" if lead else "OVERLAP_ONLY" if overlap else "NO_OVERLAP")
        require(result["SUGGESTIVE"] == str(int(above)) and result["ROBUST"] == str(int(strong))
                and result["REASON"] == reason, f"ST19 decision differs at row {i}")
        reasons[reason] += 1
        suggestive += above
        robust += strong
    return dict(rows=len(rows), cells_checked_per_mode=len(rows)*len(TISSUES),
                suggestive=suggestive, robust=robust, reasons=dict(reasons), sha256=sha(folder/"tissues.tsv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "workbook", "report"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a new report path")
    java, jar, book = [p.resolve() for p in (args.java, args.jar, args.workbook)]
    if not all(p.is_file() for p in (java, jar, book)):
        raise Unavailable("Restore Java, the OmicsMatic JAR and the original R035 workbook.")
    require(sha(book) == WORKBOOK, "Restore the original R035 MOESM3 workbook without resaving it")
    jar_hash = sha(jar)
    with zipfile.ZipFile(book) as archive:
        signals = worksheet(archive, "ST3", 3, 965, SIGNALS)
        plasma = worksheet(archive, "ST28", 4, 24, PLASMA)
        tissues = worksheet(archive, "ST19", 3, 567, TISSUES)
    runner = [java, "-jar", jar, "coloc-signals", "reported", "--format", "r035",
              "--summary", book, "--no-config", "--no-log"]
    stats = {}
    with TemporaryDirectory(prefix="R035 reported ") as scratch, localcontext() as ctx:
        ctx.prec = 80  # Exact sums and threshold products on the pinned workbook.
        for name, options in (("default", []), ("scenario", ["--h4", "0.8", "--odds", "5"])):
            folder = Path(scratch).resolve()/name
            run = subprocess.run([*runner, *options, "--out", folder], cwd=scratch, timeout=180,
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 encoding="utf8", errors="replace")
            if run.returncode == 3:
                raise Unavailable(f"{name} skipped. Check Java and input availability. {run.stdout[-600:]}")
            require(run.returncode == 0, f"{name} exit {run.returncode}. {run.stdout[-600:]}")
            stats[name] = verify_plasma(folder, plasma, bool(options))
            links = verify_links(folder, plasma, signals)
            require(stats.setdefault("signal_links", links) == links, "Plasma options altered ST3 links")
            observed = verify_tissues(folder, tissues)
            require(stats.setdefault("tissues", observed) == observed, "Plasma options altered ST19 output")
        excess = {str(i): str(total-1) for i, raw in plasma.items()
                  if (total := Decimal(raw["R"])+Decimal(raw["S"])) > 1}
    require(sha(book) == WORKBOOK and sha(jar) == jar_hash, "Inputs changed during comparison")

    def count(col):
        return len({raw[col] for raw in plasma.values()})

    report = dict(status="PASS", jar_sha256=jar_hash, workbook_sha256=WORKBOOK, sheet="ST28",
                  rows=len(plasma), fields=len(PLASMA), cells_checked_per_mode=len(plasma)*len(PLASMA),
                  groups=count("U"), proteins=count("J"), loci=count("B"), phenotypes=count("A"),
                  excess_by_row=excess, scenario_rule="PP4 > 0.8 AND PP4 > 5 * PP3", **stats)
    with args.report.open("x", encoding="utf8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(f"PASS. Both modes matched {len(plasma)} ST28 rows, {count('U')} signals and {len(tissues)} ST19 rows.")


if __name__ == "__main__":
    try:
        main()
    except Unavailable as error:
        print("SKIP3.", error, file=sys.stderr)
        sys.exit(3)
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Restore Java, JAR and workbook files and check temporary and report paths.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, InvalidOperation, KeyError, IndexError, ET.ParseError, zipfile.BadZipFile,
            subprocess.SubprocessError, OSError) as error:
        print("FAIL2.", error, "Check R035 inputs and packaged reports. Use a new report path.", file=sys.stderr)
        sys.exit(2)
