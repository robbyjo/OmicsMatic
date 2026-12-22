#!/usr/bin/env python3
"""Compare native Flagger region summaries with published human QC tables."""
import argparse
import csv
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET
import zipfile

WORKBOOKS = {
    "HPRC.xlsx": "9fbdfe2eac5ad76e0852848b1515dadca7a4465f2951e9e5faaebb8dab10d479",
    "P235.xlsx": "e3a9d79048b01e3f5bc252115cec1c1d27d29323e602338891529dcc61ce5aee",
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sheet(file, number):
    """Read nonempty rows by column letter, retaining gaps in a sparse workbook."""
    with zipfile.ZipFile(file) as book:
        strings = ET.fromstring(book.read("xl/sharedStrings.xml"))
        shared = ["".join(t.text or "" for t in s.findall(".//{*}t")) for s in strings]
        data = ET.fromstring(book.read(f"xl/worksheets/sheet{number}.xml"))
    result = []
    for row in data.findall(".//{*}row"):
        fields = {}
        for cell in row.findall("{*}c"):
            text = cell.findtext("{*}v")
            if text is not None:
                fields[cell.attrib["r"].rstrip("0123456789")] = (
                    shared[int(text)] if cell.get("t") == "s" else text)
        if fields:
            result.append(fields)
    return result


def controls(source):
    for name, pin in WORKBOOKS.items():
        require(hashlib.sha256((source / name).read_bytes()).hexdigest() == pin,
                f"Check the published version of {name}")
    index = source / "SOURCES.json"
    if index.is_file():
        for entry in json.loads(index.read_text(encoding="utf-8"))["members"]:
            path = (source / entry["name"]).resolve()
            require(path.is_relative_to(source), "Invalid reference path")
            require(hashlib.sha256(path.read_bytes()).hexdigest() == entry["sha256"],
                    f"Check the source digest for {path.name}")
    people = {}
    for n in (1, 2):
        for row in sheet(source / "P235.xlsx", n):
            if row.get("A") == "human":
                require(row["C"] not in people, "Repeated P235 identifier")
                people[row["C"]] = row["B"]
    require(Counter(people.values()) == {"HPRC": 29, "HPRC_PLUS": 18, "HGSVC": 57},
            "Check P235 Tables S1 and S2")
    subjects = {s for s, cohort in people.items() if cohort in ("HPRC", "HPRC_PLUS")}
    rows = sheet(source / "HPRC.xlsx", 5)
    require(rows[1]["A"] == "sample" and rows[1]["J"] == "total_length",
            "Check HPRC Supplementary Table 5 columns")
    expected = {(r["A"], r["B"]): r for r in rows[2:] if r["B"] in ("mat", "pat")}
    require(set(expected) == {(s, p) for s in subjects for p in ("mat", "pat")},
            "HPRC and P235 sample sets differ")
    paths = [source / sample / f"{sample}.hifi.flagger_final.simplified{ext}.bed"
             for sample in subjects for ext in ("", ".unreliable_only", ".unreliable_only.no_MT")]
    listing = "".join(p.relative_to(source).as_posix() + " " + hashlib.sha256(p.read_bytes()).hexdigest() + "\n"
                      for p in sorted(paths, key=lambda x: x.relative_to(source).as_posix()))
    require(hashlib.sha256(listing.encode()).hexdigest() ==
            "3099b7adf033d75400cd77d320e6722dc019810cb8d090dcb2537619e112013a",
            "BED digest mismatch. Use the complete April 2022 assembly release.")
    return sorted(subjects), expected


def read_output(path, keys):
    require(path.is_file(), f"Successful command omitted {path.name}")
    rows = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        names = reader.fieldnames
        require(names and len(names) == len(set(names)), f"Bad header in {path.name}")
        for row in reader:
            key = tuple(row[k] for k in keys)
            require(None not in row and None not in row.values() and key not in rows,
                    f"Malformed or duplicate row {key} in {path.name}")
            rows[key] = row
    return rows


def write_table(path, names, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        writer.writerows(rows)


def merged(intervals):
    union = []
    for a, b in sorted(intervals):
        if union and a <= union[-1][1]:
            union[-1] = (union[-1][0], max(b, union[-1][1]))
        else:
            union.append((a, b))
    return union


def length(intervals):
    return sum(b - a for a, b in intervals)


def repeated(intervals):
    # Every base covered at least twice occurs in some interval's overlap
    # with an earlier interval. A running maximum suffices for the latter.
    overlaps = []
    right = 0
    for a, b in sorted(intervals):
        if a < right:
            overlaps.append((a, min(right, b)))
        right = max(right, b)
    return merged(overlaps)


def classify(records, start, end):
    classes = defaultdict(list)
    for a, b, label in records:
        if a < end and b > start:
            classes[label].append((max(start, a), min(end, b)))
    raw = [pair for spans in classes.values() for pair in spans]
    distinct = [pair for spans in classes.values() for pair in merged(spans)]
    covered = length(merged(raw))
    flagged = length(merged(pair for label in classes if label != "Hap" for pair in classes[label]))
    conflicts = repeated(distinct)
    gaps = []
    cursor = start
    for a, b in merged(raw):
        if a > cursor:
            gaps.append((cursor, a))
        cursor = b
    if end > cursor:
        gaps.append((cursor, end))
    status = ("NO_COVERAGE" if not covered else "INCOMPLETE" if gaps else
              "CONFLICT" if conflicts else "FLAGGED" if flagged else "HAP_ONLY")
    return dict(start=start, end=end, covered_bp=covered, hap_only_bp=covered-flagged,
                flagged_bp=flagged, conflict_bp=length(conflicts), multiple_bp=length(repeated(raw)),
                uncovered_bp=length(gaps), status=status), conflicts, gaps


def predictions(tracks):
    """Use test windows on released blocks, without assigning them to any gene."""
    windows = {}
    contigs = {}
    for sample, path in tracks:
        groups = defaultdict(list)
        with path.open(encoding="utf-8") as f:
            require(f.readline().startswith("track "), f"Check {path.name} header")
            for line in f:
                contig, a, b, label, *_ = line.split()
                require(contig.startswith(sample + "#") and 0 <= int(a) < int(b)
                        and label in ("Hap", "Err", "Col", "Dup", "Unk"), "Invalid assembly BED")
                groups[contig].append((int(a), int(b), label))
        transition = False
        for c, records in sorted(groups.items()):
            end = max(r[1] for r in records)
            metrics, conflicts, gaps = classify(records, 0, end)
            contigs[(c,)] = metrics
            bounds = conflicts + gaps + [(max(0, a-1), b+1) for a, b in gaps]
            if not transition:
                bounds.append((end-1, end+1))
                ordered = sorted(records)
                for (_, b, left), (a, _, right) in zip(ordered, ordered[1:]):
                    if a == b and left != right:
                        bounds.extend([(a-1, a), (a, a+1), (a-1, a+1)])
                        transition = True
                        break
            for a, b in bounds:
                windows[(f"test{len(windows)}",)] = dict(contig=c, **classify(records, a, b)[0])
    windows[("absent",)] = dict(contig="HG002#1#ABSENT", **classify([], 0, 100)[0])
    require({"CONFLICT", "NO_COVERAGE", "HAP_ONLY", "FLAGGED"} <= {r["status"] for r in windows.values()},
            "Insufficient regional controls")
    require(any(r["status"] == "INCOMPLETE" for r in windows.values()), "Missing gap controls")
    return contigs, windows


def verify_output(path, key, expected):
    actual = read_output(path, [key])
    require(expected.keys() == actual.keys(), f"{path.name} missing or extra identifiers")
    for k, row in expected.items():
        for name, value in row.items():
            require(actual[k][name] == str(value), f"{path.name} mismatch at {k}, {name}")
    return dict(rows=len(actual), status=dict(sorted(Counter(r["status"] for r in actual.values()).items())),
                totals={k: sum(r[k] for r in expected.values()) for k in next(iter(expected.values()))
                        if k.endswith("_bp")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "jar", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    source = args.source.resolve()
    subjects, expected = controls(source)
    if not args.jar.is_file():
        raise FileNotFoundError(args.jar)
    tracks = [(s, source / s / f"{s}.hifi.flagger_final.simplified.bed") for s in subjects]
    contigs, windows = predictions(tracks)
    out = args.out.resolve()
    out.mkdir(parents=True)
    write_table(out / "tracks.tsv", ["subject", "bed"], tracks)
    write_table(out / "regions.tsv", ["region", "contig", "start", "end"],
                ((k[0], r["contig"], r["start"], r["end"]) for k, r in windows.items()))
    dest = out / "run"
    run = subprocess.run([args.java, "-Xmx1g", "-jar", args.jar.resolve(), "flagger", "regions",
                          "--input", out / "tracks.tsv", "--regions", out / "regions.tsv",
                          "--out", dest, "--no-config", "--no-log"])
    if run.returncode:
        return 3 if run.returncode == 3 else 2

    table = read_output(dest / "table5.tsv", ["sample", "haplotype"])
    require(expected.keys() == table.keys(), "Check Table 5 sample and haplotype IDs")
    fields = ("erroneous", "falsely_duplicated", "haploid", "collapsed", "unknown",
              "total_unreliable", "total_unreliable_percent", "total_length")
    for key, row in expected.items():
        for column, field in zip("CDEFGHIJ", fields, strict=True):
            require(Decimal(row[column]) == Decimal(table[key][field]), f"Table 5 mismatch {key} {field}")

    count = 0
    for sample in subjects:
        for suffix in ("", ".no_MT"):
            src = source / sample / f"{sample}.hifi.flagger_final.simplified.unreliable_only{suffix}.bed"
            target = dest / "unreliable" / f"{sample}{suffix}.bed"
            require(target.is_file() and target.read_bytes() == src.read_bytes(),
                    f"Missing or altered BED export {target.name}")
            count += 1
    lengths = [int(row["total_length"]) for row in table.values()]
    unreliable = [int(row["total_unreliable"]) for row in table.values()]
    summary = dict(historical_bp=sum(lengths), historical_unreliable_bp=sum(unreliable),
                   mean_unreliable_mb=sum(unreliable)/len(table)/1e6,
                   mean_unreliable_percent=sum(100*x/y for x, y in zip(unreliable, lengths))/len(table),
                   matched_hprc_subjects=len(subjects), table5_rows=len(table), identical_bed_exports=count,
                   contigs=verify_output(dest / "contigs.tsv", "contig", contigs),
                   regions=verify_output(dest / "regions.tsv", "region", windows),
                   workbook_sha256=WORKBOOKS)
    (out / "results.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except FileNotFoundError as exc:
        print("SKIP3. Restore Java, the JAR and reference inputs.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, IndexError,
            csv.Error, ET.ParseError, zipfile.BadZipFile) as exc:
        print("FAIL2. Check the source release and the Java outputs. Retry in a new directory.",
              exc, file=sys.stderr)
        sys.exit(2)
