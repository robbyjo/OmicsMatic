"""Prepare the published R037, R040 and R041 controls for catalog-match (Python 3.11+)."""
import argparse
import csv
import hashlib
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path


def sha256(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def read_string(node):
    return "".join(t.text or "" for t in node.findall(".//{*}t"))


def sheet(path, number):
    """Read the fixed worksheets by physical row and column, including interior blanks."""
    with zipfile.ZipFile(path) as book:
        shared = [read_string(node) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        with book.open(f"xl/worksheets/sheet{number}.xml") as data:
            for _, row in ET.iterparse(data):
                if not row.tag.endswith("}row"):
                    continue
                fields = []
                for cell in row.findall("{*}c"):
                    ref = cell.get("r")
                    column = 0
                    for letter in re.match("[A-Z]+", ref)[0]:
                        column = column * 26 + ord(letter) - 64
                    value = cell.findtext("{*}v") or ""
                    if cell.get("t") == "s":
                        value = shared[int(value)]
                    elif cell.get("t") == "inlineStr":
                        value = read_string(cell)
                    if cell.get("t") == "e":
                        raise ValueError(f"Cell error in {path.name} sheet {number} {ref}")
                    fields.extend([""] * (column - 1 - len(fields)))
                    fields.append(value)
                if any(fields):
                    yield int(row.get("r")), fields
                row.clear()


SOURCES = {
    "R037": ("41586_2025_9350_MOESM3_ESM.xlsx",
             "40854e9ee36bdce7ed60e923180addc21fa514eaeaa328e28ce7ebdc361001f7",
             "10.1038/s41586-025-09350-y"),
    "R040": ("41586_2025_10054_MOESM3_ESM.xlsx",
             "6579f2cc213a01e08d9bba442b79b01a88ce6df42d3e2e424b5ac2e3847d376c",
             "10.1038/s41586-025-10054-6"),
    "R041": ("41586_2025_10087_MOESM3_ESM.xlsx",
             "bf44355a3c467e94794ebb82c8b3323ad055ee4591634eac52a208562276dd93",
             "10.1038/s41586-025-10087-x"),
}
LOCI = ("id", "trait", "chrom", "start", "end", "p")


def integer(value):
    """Remove only display padding and properly grouped thousands separators."""
    value = value.strip()
    if not re.fullmatch(r"(?:[1-9]\d*|[1-9]\d{0,2}(?:,\d{3})+)", value):
        raise ValueError(f"Invalid positive integer {value!r}")
    return value.replace(",", "")


def probability(value):
    value = value.strip()
    parsed = Decimal(value)
    if not parsed.is_finite() or not 0 <= parsed <= 1:
        raise ValueError(f"Invalid probability or r2 {value!r}")
    return value


def write_table(dest, name, columns, rows):
    if not rows:
        raise ValueError(f"No records in {name}")
    if columns[0] == "id" and columns[1] == "trait" and len(set(row[0] for row in rows)) != len(rows):
        raise ValueError(f"Nonunique locus IDs in {name}")
    with (dest / name).open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE)
        writer.writerow(columns)
        for row in rows:
            if len(row) != len(columns):
                raise ValueError(f"Column mismatch in {name}")
            writer.writerow(row)


def tpmi(path):
    # S16 defines one or more exact terms per supplied phecode or trait abbreviation.
    mappings = [(s[0], s[1]) for n, s in sheet(path, 16) if n > 2]
    mapped = {k for k, _ in mappings}
    signals = []
    labels, unmapped, zeros = Counter(), Counter(), []
    for n, s in sheet(path, 4):
        if n <= 2:
            continue
        key = f"S4_{n}"
        term, variant, chrom = s[0], s[2], integer(s[3].removeprefix("chr"))
        pos, p = integer(s[4]), probability(s[10])
        reported = s[15] if len(s) > 15 else ""
        labels[reported] += 1
        if term not in mapped:
            unmapped[term] += 1
        if Decimal(p) == 0:
            zeros.append(key)
        signals.append((key, term, chrom, pos, pos, p, variant, reported))
    details = {
        "signals": len(signals), "mapping_rows": len(mappings), "mapped_codes_in_s16": len(mapped),
        "unmapped_signal_counts": dict(sorted(unmapped.items())), "reported_zero_p": zeros,
        "s4_labels": dict(labels),
        "policy": "Physical S4 row IDs. Preserve blank novelty labels and unmapped codes. "
                  "S16 codes and mapped terms are literal, including leading zeros.",
    }
    return signals, mappings, details


def interactions(path):
    # R040's first worksheet is a contents page. Sheets 7 and 8 are S6 and S7.
    signals, curated, source = [], [], {}
    for n, s in sheet(path, 7):
        if n <= 4 or len(s) < 15 or s[9] != "Combined on the Cauchy distribution":
            continue
        key, chrom, pos = f"S6_{n}", integer(s[5]), integer(s[6])
        signals.append((key, s[1], chrom, pos, pos, probability(s[14])))
        source[key] = {"biobank": s[0], "locus": s[2], "variant": s[4]}
    for n, s in sheet(path, 8):
        if n <= 3:
            continue
        if s[0] not in ("G×E interaction", "joint test"):
            raise ValueError(f"Unexpected S7 test at row {n}")
        curated.append((s[0], s[2], integer(s[4]), integer(s[5]), integer(s[6]), probability(s[7])))
    if len(signals) != 100:
        raise ValueError("Expected 100 combined Cauchy discovery signals")
    details = {
        "s6_signals": source, "s7_test_counts": dict(Counter(row[0] for row in curated)),
        "s7_repeated_projected_rows": len(curated) - len(set(curated)),
        "policy": "Use S6 combined discovery tests only. Preserve S7 test types and repeated rows. "
                  "PubMed IDs and positions are numeric fields with printed thousands separators removed.",
    }
    return signals, curated, details


def cnv_key(value):
    # Equivalence is limited to the single separator immediately after G or L.
    if not re.fullmatch(r"[GL][-:]\d+-\d+-\d+", value):
        raise ValueError(f"Unexpected CNV identifier {value!r}")
    return value[0] + "-" + value[2:]


def cnvs(path):
    chosen, source = {}, defaultdict(list)
    zero_p, excluded = [], []
    for tab, col, pv in [(4, 9, 12), (5, 8, 14)]:
        for n, s in sheet(path, tab):
            if n == 1:
                continue
            tag, key = f"S{tab}_{n}", cnv_key(s[0])
            chrom = integer(s[col].removeprefix("chr"))
            start, end = integer(s[col+1]), integer(s[col+2])
            if key != "-".join([s[col-1], chrom, start, end]) or int(end) < int(start):
                raise ValueError(f"CNV ID and interval disagree at {tag}")
            p = probability(s[pv])
            if Decimal(p) >= Decimal("1e-6"):
                excluded.append(tag)
                continue
            if Decimal(p) == 0:
                zero_p.append(tag)
            source[key].append([tag, s[0], p])
            if key not in chosen or Decimal(p) < Decimal(chosen[key][-1]):
                chosen[key] = (key, "all", chrom, start, end, p)

    evidence, outside = defaultdict(list), Counter()
    for tab in (6, 7):
        for n, s in sheet(path, tab):
            if n == 1:
                continue
            key = cnv_key(s[0])
            if key not in chosen:
                outside[f"S{tab}"] += 1
                continue
            if not s[1] or s[1].strip() != s[1]:
                raise ValueError(f"Missing or padded SNP in S{tab} row {n}")
            evidence[key, s[1]].append([f"S{tab}_{n}", s[0], probability(s[2])])

    ld, conflicts = [], []
    for (key, snp), records in sorted(evidence.items()):
        if len({Decimal(record[2]) for record in records}) > 1:
            conflicts.append({"id": key, "snp": snp, "records": records})
        else:
            ld.append((key, snp, records[0][2]))
    details = {
        "s4_s5_by_id": dict(source), "excluded_p_ge_1e_6": excluded, "reported_zero_p": zero_p,
        "ld_rows_outside_s4_s5_intervals": dict(outside),
        "ld_rows_for_selected_intervals": sum(map(len, evidence.values())),
        "ld_unique_pairs_before_conflict_check": len(evidence),
        "ld_conflicts_excluded": conflicts,
        "non_rsid_pairs_preserved": sum(not re.fullmatch(r"rs\d+", s[1]) for s in ld),
        "cnvs_without_unambiguous_ld": sorted(chosen.keys() - {s[0] for s in ld}),
        "policy": "G: and L: prefixes are represented as G- and L- after cross-checking S4/S5 "
                  "type and endpoints. Minimum P per type and interval across phenotypes, retaining "
                  "printed zeros. S6 LD and S7 R2 are used as published. No estimation or replacement. "
                  "Collapse agreeing duplicates, exclude conflicting pairs and keep original SNP text. "
                  "Evidence records contain the physical sheet row, original CNV ID and value.",
    }
    return list(chosen.values()), ld, details


def prepare(workbooks, dest):
    """Write controls to a new directory. Input filenames and content hashes must match."""
    if dest.exists():
        raise FileExistsError(dest)
    books, sources = {}, {}
    for label, (filename, expected, doi) in SOURCES.items():
        path = workbooks / label / filename
        if sha256(path) != expected:
            raise ValueError(f"Unexpected {label} workbook contents: {filename}")
        books[label] = path
        sources[label] = {"file": f"{label}/{filename}", "doi": doi, "sha256": expected,
                          "bytes": path.stat().st_size}
    taiwan, mapping, r037 = tpmi(books["R037"])
    signals, curated, r040 = interactions(books["R040"])
    loci, ld, r041 = cnvs(books["R041"])
    tables = {
        "tpmi.tsv": (LOCI + ("variant", "reported"), taiwan),
        "mapping.tsv": (("trait", "term"), mapping),
        "cnv.tsv": (LOCI, loci),
        "ld.tsv": (("id", "snp", "r2"), ld),
        "gxe.tsv": (LOCI, signals),
        "curated.tsv": (("test", "trait", "pubmed", "chrom", "pos", "p"), curated),
    }
    dest.mkdir(parents=True)
    report = {"sources": sources, "outputs": {}, "R037": r037, "R040": r040, "R041": r041,
              "coordinates": "Original positions only. Confirm build compatibility before matching."}
    for name, (columns, rows) in tables.items():
        write_table(dest, name, columns, rows)
        report["outputs"][name] = {"rows": len(rows), "sha256": sha256(dest / name)}
    with (dest / "prepare.json").open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2, ensure_ascii=False)
        out.write("\n")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbooks", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    summary = prepare(args.workbooks, args.out)
    print(json.dumps(summary["outputs"], indent=2))
    print("Review prepare.json for missing mappings, reported zeros and excluded conflicting LD pairs.")
