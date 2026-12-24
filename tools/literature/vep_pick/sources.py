#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare P136 annotations with VEP 87 and check the distinct P152 transcript policy."""
import argparse
from collections import Counter
import hashlib
import io
import itertools
import json
from pathlib import Path
import re
import sys
import shutil
import subprocess
from xml.etree import ElementTree as ET
import zipfile


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
ENSEMBL = "https://raw.githubusercontent.com/Ensembl/"
TABLES = "41588_2024_1913_MOESM3_ESM.xlsx"
SOURCES = {
    "P136.xml": (PMC + "PMC11525193.1/PMC11525193.1.xml",
                 "7daf4391c4f89b38930128e04a2198eb1a3d2558b7b470cf7fb27423da254c3f"),
    "P152.xml": (PMC + "PMC11549045.1/PMC11549045.1.xml",
                 "bc965eaa9a8c4d6ba8de635070df632a6a1ce9b16a64513884cb8f926518427a"),
    TABLES: (PMC + "PMC11525193.1/" + TABLES,
             "ed5a3c40749fe997510775f7030b0934dc181fc74dc365cfa9ff7c9ff0823702"),
    "87-Constants.pm": (ENSEMBL + "ensembl-variation/314c4e3f5708d9060605b7822b5cb8d4d867278c/"
                        "modules/Bio/EnsEMBL/Variation/Utils/Constants.pm",
                        "6d0aaae214c1092eb4f318a473ff4eb6115be8b2106fc00e3d8011c184a29a23"),
    "87-Config.pm": (ENSEMBL + "ensembl-vep/b88221ce855193b5cdd86c5d6dd1a27fe16bf715/"
                     "modules/Bio/EnsEMBL/VEP/Config.pm",
                     "5a6f6d020175959ae8d82e81e67c7a6a668358c2805c8c71129a74f75db1dc60"),
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def methods(data, doi, index, markers):
    root = ET.fromstring(data)
    ids = {item.get("pub-id-type"): item.text for item in root.findall(".//article-id")}
    require(ids.get("doi") == doi, "Unexpected article DOI")
    paragraphs = root.findall(".//body//p")
    text = " ".join("".join(paragraphs[index - 1].itertext()).split())
    require(all(key in text for key in markers), f"Check Methods paragraph {index} of {doi}")
    return {"doi": doi, "pmid": ids["pmid"], "body_paragraph": index}


def vep87(constants, config):
    orders = re.findall(r"pick_order\s*=>\s*\[qw\(([^)]+)\)\]", config.decode())
    require(len(orders) == 2 and orders[0] == orders[1], "Check release 87 pick defaults")
    terms = {}
    # Parse only the generated overlap objects. Other feature definitions also have SO IDs.
    for block in constants.decode().split("Variation::OverlapConsequence->new_fast({")[1:]:
        fields = dict(re.findall(r"'(SO_term|SO_accession|impact|rank)'\s*=>\s*'([^']+)'",
                                 block.split("\n}", 1)[0]))
        accession = fields["SO_accession"]
        require(accession not in terms, "Duplicate release 87 SO accession")
        terms[accession] = dict(term=fields["SO_term"], rank=int(fields["rank"]), impact=fields["impact"])
    require(len(terms) == 35, "Check the release 87 consequence inventory")
    return orders[0].split(), terms


def worksheet(book, strings, number, name):
    sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
    sheet = sheets[number - 1]
    require(sheet.get("name") == name, f"Check the name of ST{number}")
    rel = sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
    links = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
    path = next(node.attrib["Target"] for node in links if node.get("Id") == rel)
    xml = ET.fromstring(book.read("xl/" + path))
    rows = {}
    for row in xml.findall(".//{*}row"):
        n = row.attrib["r"]
        values = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is not None:
                col = cell.attrib["r"][:-len(n)]
                values[col] = strings[int(value)] if cell.get("t") == "s" else value
        rows[int(n)] = values
    return rows, xml


def class_table(rows, xml, terms):
    # IMPACT is printed once per merged range. Never extend it past the range.
    for merged in xml.findall(".//{*}mergeCell"):
        match = re.fullmatch(r"B(\d+):B(\d+)", merged.attrib["ref"])
        if match:
            start, end = map(int, match.groups())
            for n in range(start + 1, end + 1):
                rows[n]["B"] = rows[start]["B"]
    impact = {rows[n]["C"]: rows[n]["B"] for n in range(3, 39)}
    require(len(impact) == 36 and all(re.fullmatch(r"SO:\d{7}", k) for k in impact),
            "Check the ST15 accession column")
    shared = [key for key in impact if key in terms]
    differences = [
        dict(accession=key, term=terms[key]["term"], st15=impact[key], vep87=terms[key]["impact"])
        for key in shared if impact[key] != terms[key]["impact"]
    ]
    # Compare relative order, not ordinal positions. A tied rank has no direction.
    inversions, ties = [], []
    for a, b in itertools.combinations(shared, 2):
        first, second = terms[a]["rank"], terms[b]["rank"]
        if first > second:
            inversions.append([a, b])
        elif first == second:
            ties.append([a, b])
    return {
        "st15_terms": len(impact), "vep87_terms": len(terms), "shared_terms": len(shared),
        "st15_only": sorted(impact.keys() - terms.keys()), "vep87_only": sorted(terms.keys() - impact.keys()),
        "st15_impact_counts": dict(Counter(impact.values())),
        "vep87_impact_counts": dict(Counter(t["impact"] for t in terms.values())),
        "impact_differences": differences, "pairs_compared": len(shared) * (len(shared) - 1) // 2,
        "tied_rank_pairs": ties, "reversed_pairs_in_st15_order": inversions,
        "interpretation": "The table groups consequences for reporting. Its order does not specify a pick algorithm.",
    }


def published_picks(rows, terms):
    require([rows[2][col] for col in "ABCDENP"] ==
            ["CHR", "POS", "REF", "ALT", "rsID", "Consequence", "Transcript ID"], "Check ST6 columns")
    by_variant = {}
    known = {t["term"] for t in terms.values()}
    observed, identifiers = Counter(), Counter()
    missing = compound = 0
    for n in range(3, 829):
        row = rows[n]
        variant = tuple(row[col] for col in "ABCD")
        require(variant[1].isdigit(), f"Invalid ST6 position on row {n}")
        by_variant.setdefault(variant, set()).add((row["N"], row["P"]))
        names = row["N"].split(",") if row["N"] != "-" else []
        missing += not names
        compound += len(names) > 1
        observed.update(names)
        label = row["E"]
        category = ("rs" if re.fullmatch(r"rs\d+", label) else "missing" if label == "-"
                    else "coordinate" if label == ":".join(variant) else "other")
        identifiers[category] += 1
    return {
        "rows": sum(identifiers.values()), "distinct_variants": len(by_variant),
        "variants_with_multiple_consequence_transcript_pairs": sum(len(v) > 1 for v in by_variant.values()),
        "missing_consequence_rows": missing, "compound_consequence_rows": compound,
        "terms_outside_vep87": sorted(observed.keys() - known), "identifier_rows": dict(identifiers),
        "interpretation": "ST6 reports outcomes across traits. The original candidate annotations are unavailable here.",
    }


def audit(directory):
    sources, inputs = {}, {}
    for name, (url, expected) in SOURCES.items():
        data = (directory / name).read_bytes()
        digest = hashlib.sha256(data).hexdigest()
        require(digest == expected, f"SHA-256 mismatch for {name}. Restore the original bytes from {url}")
        sources[name] = dict(url=url, sha256=digest, bytes=len(data))
        inputs[name] = data

    p136 = methods(inputs["P136.xml"], "10.1038/s41588-024-01913-5", 36,
                   ["VEP", "v.87", "--pick", "rsID", "chromosome:position", "Table 15"])
    p136.update(vep_release=87, option="--pick", unit="variant", identifier_fallback="CHROM:POS:REF:ALT")
    p152 = methods(inputs["P152.xml"], "10.1038/s41588-024-01930-4", 40,
                   ["VEP", "protein-coding", "Ensembl release 100", "MANE", "APPRIS or Ensembl"])
    p152.update(gene_region_release=100, vep_release=None, transcript_priority=["MANE", "APPRIS or Ensembl"],
                interpretation="Protein-coding transcript assignments need a study map. Fallback ties are unspecified.")
    order, terms = vep87(inputs["87-Constants.pm"], inputs["87-Config.pm"])
    with zipfile.ZipFile(io.BytesIO(inputs[TABLES])) as book:
        strings = ["".join(item.itertext()) for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        classes = class_table(*worksheet(book, strings, 15, "ST15 Sqeuence ontologies"), terms)
        observed, _ = worksheet(book, strings, 6, "ST6 PPI > 0.9")
        picks = published_picks(observed, terms)
    return dict(schema_version=1, sources=sources, P136=p136, P152=p152, vep87_default_pick_order=order,
                ST15=classes, ST6=picks, study_reproduced=False)


def check_java(args, report):
    """Stream only terms, preserving compounds. ST6 has no candidate transcript sets."""
    if not args.jar or not args.java or not args.jar.is_file() or not shutil.which(args.java):
        raise FileNotFoundError("Supply --java with a JDK and --jar with the tested project executable")
    checker = Path(__file__).with_name("CheckRanks.java")
    if not checker.is_file():
        raise FileNotFoundError("Restore CheckRanks.java beside this script")
    data = {}
    for name in (TABLES, "87-Constants.pm", "87-Config.pm"):
        data[name] = (args.source / name).read_bytes()
        require(hashlib.sha256(data[name]).hexdigest() == SOURCES[name][1], f"Changed {name}")
    _, info = vep87(data["87-Constants.pm"], data["87-Config.pm"])
    ranks = {v["term"]: v["rank"] for v in info.values()}
    with zipfile.ZipFile(io.BytesIO(data[TABLES])) as book:
        strings = ["".join(item.itertext()) for item in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        rows, _ = worksheet(book, strings, 6, "ST6 PPI > 0.9")
    inputs = [rows[n]["N"].split(",") for n in range(3, 829) if rows[n]["N"] != "-"]
    expected = [min(ranks[x] for x in names) for names in inputs]
    labels = "".join("&".join(names) + "\n" for names in inputs)
    p = subprocess.run([args.java, "--class-path", args.jar, checker], input=labels,
                       capture_output=True, timeout=120, text=True, encoding="utf-8", errors="replace")
    require(p.returncode == 0, "Use JDK 17+ with the native picker. " + p.stderr[-450:])
    actual = [int(value) for value in p.stdout.splitlines()]
    require(expected == actual, "A published consequence differs from the VEP 87 minimum rank")
    report["ST6_java_check"] = dict(nonmissing=len(actual), missing=report["ST6"]["missing_consequence_rows"],
                                    compounds=sum(len(t) > 1 for t in inputs), rank_counts=dict(sorted(Counter(actual).items())),
                                    original_candidates_tested=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True, help="Directory with five original pinned inputs")
    parser.add_argument("--out", type=Path, required=True, help="New JSON report in an existing directory")
    parser.add_argument("--java", help="With --jar, verify published VEP 87 consequence ranks")
    parser.add_argument("--jar", type=Path, help="Local executable project JAR")
    args = parser.parse_args()
    try:
        missing = [name for name in SOURCES if not (args.source / name).is_file()]
        if missing:
            print("SKIP3. Restore these original files under --source and retry.", file=sys.stderr)
            for name in missing:
                print(f"{name} from {SOURCES[name][0]} (SHA-256 {SOURCES[name][1]})", file=sys.stderr)
            return 3
        report = audit(args.source)
        if args.java or args.jar:
            check_java(args, report)
        with args.out.open("x", encoding="utf-8", newline="\n") as out:
            out.write(json.dumps(report, indent=2, allow_nan=False) + "\n")
    except (FileNotFoundError, PermissionError) as error:
        print(f"SKIP3. {error}. Restore the prerequisites and retry.", file=sys.stderr)
        return 3
    except (OSError, subprocess.SubprocessError, ValueError, KeyError, IndexError, StopIteration, ET.ParseError, zipfile.BadZipFile) as error:
        print(f"FAIL2. {error}. Check source files and use a new writable --out path.", file=sys.stderr)
        return 2
    print("WARNING. ST15 and VEP 87 differ in vocabulary, impact and ordering. "
          "Review ST15 and the incomplete ST6 identifiers before interpretation.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
