#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent checks for R006 aggregate recurrence and supplied human cohort counts."""
import argparse
import csv
import hashlib
import json
import random
import subprocess
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

ROOT = "https://raw.githubusercontent.com/bioc/MesKit/508bb658848a0853e694e25ca20cdaca722b6d25/inst/extdata/"
SOURCES = {
    "R006.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx",
                  "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"),
    "CRC_HZ.maf": (ROOT + "CRC_HZ.maf", "0edf2075b9415490e062ddfe10b371e52748e451bfc509faefb21e7ee4787f8f"),
    "CRC_HZ.clin.txt": (ROOT + "CRC_HZ.clin.txt", "a6f9ac997cec0e1221db655c1b91d464232b41c22b21fa0a75b4fa0280c932bf"),
}

def check(condition, label):
    if not condition:
        raise ValueError(label)

def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def write(path, rows):
    with path.open("x", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)

def sheet(book, n):
    """Read the pinned workbook's nonempty cells by column, leaving printed labels intact."""
    import io
    import zipfile
    import xml.etree.ElementTree as ET
    with zipfile.ZipFile(io.BytesIO(book)) as z:
        strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                   for s in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")]
        data = ET.fromstring(z.read(f"xl/worksheets/sheet{n}.xml"))
        rows = []
        for row in data.findall(".//{*}row"):
            values = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    col = cell.attrib["r"].rstrip("0123456789")
                    values[col] = strings[int(value)] if cell.get("t") == "s" else value
            if values:
                rows.append(values)
        return rows


def compare(path, fields, expected, numeric=()):
    rows = read(path)
    keys = [tuple(row[c] for c in fields) for row in rows]
    check(len(keys) == len(set(keys)) and set(keys) == set(expected), "identifiers in " + path.name)
    for key, row in zip(keys, rows):
        ref = expected[key]
        check(set(row) == set(fields) | set(ref), "columns in " + path.name)
        for col, value in ref.items():
            if col in numeric:
                check(abs(float(row[col]) - value) < 1e-14, col)
            else:
                check(row[col] == str(value), col)

def check_book(book, out):
    data = sheet(book, 1)
    panel = {r["A"] for r in sheet(book, 3)[2:]}
    check(len(panel) == 56 and len(data) == 165 and "hypermutated" in data[-1]["A"], "R006 table layout")
    check(data[1]["B"].endswith("(n=100)") and data[1]["C"].endswith("(n=323)"), "denominators")
    expected = {}
    bands = Counter()
    for r in data[2:-1]:
        gene = r["A"]
        # Compare absolute differences to half a last printed unit. No possible ties for n=100 or n=323.
        d = [i for i in range(101) if abs(Decimal(i)/100 - Decimal(r["B"])) < Decimal("0.00005")]
        c = [i for i in range(324) if abs(Decimal(i)/323 - Decimal(r["C"])) < Decimal("0.00005")]
        check(len(d) == 1 and d[0] >= 2 and len(c) <= 1 and (gene,) not in expected, "discovery gene")
        status = ("INCOMPATIBLE" if not c else "ZERO" if c == [0] else "ONE" if c == [1] else "AT_LEAST_TWO")
        bands[status] += 1
        expected[gene,] = dict(panel=int(gene in panel), discovery_fraction=r["B"],
            discovery_compatible_count=d[0], discovery_ge4pct=int(d[0] >= 4), comparison_fraction=r["C"],
            comparison_compatible_count=c[0] if c else "NA", comparison_status=status)
    compare(out / "frequencies.tsv", ["gene"], expected)
    summary = dict(published_genes=len(expected), discovery_ge4pct=sum(r["discovery_ge4pct"] for r in expected.values()),
                   comparison_zero=bands["ZERO"], comparison_one=bands["ONE"],
                   comparison_at_least_two=bands["AT_LEAST_TWO"], comparison_incompatible=bands["INCOMPATIBLE"],
                   panel_genes=len(panel), overlap=sum(r["panel"] for r in expected.values()))
    check(list(summary.values()) == [162, 33, 93, 26, 42, 1, 56, 34], "R006 frequency distribution")
    check(expected["FLT3",]["comparison_status"] == "INCOMPATIBLE", "FLT3 precision")
    check([{k:str(v) for k,v in summary.items()}] == read(out / "summary.tsv"), "R006 summary")
    return summary, panel

def meskit(source, panel):
    # Numeric demonstration only. This example's consequence labels do not establish clinical eligibility.
    classes = {"Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation",
               "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins"}
    samples = [(r["Tumor_Sample_Barcode"], r["Patient_ID"], "discovery", 0)
               for r in read(source / "CRC_HZ.clin.txt")]
    data = read(source / "CRC_HZ.maf")
    genes = [(g, 0, int(g in panel)) for g in sorted({r["Hugo_Symbol"] for r in data})]
    events = [(r["Tumor_Sample_Barcode"], f"row{i}", r["Hugo_Symbol"], r["VAF"],
               int(r["Variant_Classification"] in classes)) for i, r in enumerate(data)]
    check([len(x) for x in (samples, genes, events)] == [57, 3178, 38337], "MesKit shape")
    check(len(set(p for s,p,c,h in samples)) == 6, "MesKit patients")
    return samples, genes, events

def synthetic():
    rng = random.Random(607)
    samples = [(f"s{2*i+j}", f"p{i}", "discovery" if i < 100 else "comparison", int(i in (0,1)))
               for i in range(423) for j in range(1 + (i % 3 == 0))]
    genes = [(f"g{i}", int(i % 37 == 0), int(i % 7 == 0)) for i in range(301)]
    events = []
    for i in range(13000):
        s, _, _, _ = rng.choice(samples)
        g, _, _ = rng.choice(genes)
        v = rng.choice([".02", ".0200000001", "0", "1", ".01999999999999999999", ".05"])
        events.append((s, f"e{i}", g, v, rng.randrange(2)))
    return samples, genes, events

def check_patients(data, folder):
    samples, genes, events = data
    groups = defaultdict(set)
    frequency_only = set()
    patient = {}
    for sample, who, group, flag in samples:
        patient[sample] = who
        groups[group].add(who)
        if flag:
            frequency_only.add(who)
    excluded = {g for g,x,p in genes if x}
    assessed = {g for g,x,p in genes} - excluded
    panel = {g for g,x,p in genes if p} - excluded
    calls = defaultdict(set)
    naive = defaultdict(set)
    audit = Counter()
    for s,e,g,v,a in events:
        why = ("excluded_gene" if g in excluded else "not_altering" if not a else
               "below_vaf" if Decimal(v)*100 < 2 else "retained")
        audit[why] += 1
        if why == "retained":
            calls[patient[s]].add(g)
            naive[g].add(s)
    fields = ["excluded_gene", "not_altering", "below_vaf", "retained"]
    expected_review = dict(observations=str(len(events)), **{k:str(audit[k]) for k in fields})
    check(read(folder / "review.tsv") == [expected_review], "row disposition")
    def counts(people):
        return Counter(g for p in people for g in calls[p])
    discovery = counts(groups["discovery"] - frequency_only)
    selected = {g for g in assessed if discovery[g] >= 2}
    detail, summary = {}, {}
    for group, people in groups.items():
        eligible = people - frequency_only
        yes, all_hits = counts(eligible), counts(people)
        hits = sum(bool(calls[p] & panel) for p in people)
        high = {g for g in selected if all_hits[g] * 25 >= len(people)}
        for g in assessed:
            detail[g, group] = dict(panel=int(g in panel), patients=len(people), eligible=len(eligible),
                carriers=all_hits[g], eligible_carriers=yes[g], frequency=all_hits[g] / len(people),
                recurrence="RECURRENT" if yes[g] >= 2 else "BELOW_TWO",
                discovery_selected=int(g in selected), selected_ge4pct=int(g in high))
        summary[group,] = dict(patients=len(people), eligible=len(eligible), included_genes=len(assessed),
            excluded_genes=len(excluded), discovery_selected=len(selected),
            selected_recurrent=sum(yes[g] >= 2 for g in selected), selected_ge4pct=len(high),
            assessed_panel_genes=len(panel), patients_with_panel_hit=hits if panel else "NA",
            patients_without_panel_hit=len(people)-hits if panel else "NA")
    compare(folder / "genes.tsv", ["gene", "cohort"], detail, {"frequency"})
    compare(folder / "summary.tsv", ["cohort"], summary)
    result = dict(rows=len(events), samples=len(samples), patients=len(set(patient.values())), genes=len(genes),
                  retained=audit["retained"], patient_gene_pairs=sum(map(len, calls.values())),
                  discovery_selected=len(selected), checked_gene_cohort_rows=len(detail))
    if len(groups) == 1 and not frequency_only:
        result.update(repeated_samples_only=sum(len(naive[g]) >= 2 and g not in selected for g in assessed))
    return result

def run(args):
    source = args.source.resolve()
    out = args.out.resolve()
    for name, (_, digest) in SOURCES.items():
        check(hashlib.sha256((source / name).read_bytes()).hexdigest() == digest, "check " + name)
    out.mkdir(parents=True, exist_ok=False)
    def invoke(name, *argv):
        target = out / name
        subprocess.run([args.java, "-jar", str(args.jar.resolve()), "clone-tracking", *argv,
                        "--out", str(target), "--no-config", "--no-log"], check=True, cwd=out)
        check(json.loads((target / "analysis-status.json").read_text())["exit_code"] == 0, name)
        check("Churchill execution is skipped" in (target / "WARNINGS.md").read_text(), "execution warning")
        return target
    book = source / "R006.xlsx"
    audit, panel = check_book(book.read_bytes(), invoke("published", "recurrence-table", "--input", str(book)))
    report = dict(workbook=audit, study_patient_events_reconstructed=False, churchill_executed=False)
    for name, data in [("control", meskit(source, panel)), ("synthetic", synthetic())]:
        for key, header, rows in zip(("subjects","genes","input"),
                ("sample patient cohort frequency_only", "gene exclude panel",
                 "sample event gene vaf protein_altering"), data):
            write(out / f"{name}-{key}.tsv", [header.split(), *rows])
        target = invoke(name, "recurrence", "--input", name+"-input.tsv", "--subjects",
                        name+"-subjects.tsv", "--genes", name+"-genes.tsv")
        report[name] = check_patients(data, target)
    print("WARNING. Confirm FLT3 frequency and denominator. Patient counts cannot be recovered from percentages alone.")
    return report

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "source", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    try:
        result = run(args)
        report = json.dumps(result, indent=2, allow_nan=False) + "\n"
        (args.out / "results.json").write_bytes(report.encode())
        print(report)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Restore Java and all three source files. Missing {exc.filename}\n")
    except (OSError, ValueError, subprocess.CalledProcessError, KeyError, IndexError) as exc:
        parser.exit(2, f"FAIL2. Check pinned files and versions. Discard this run and retry in a new directory. {exc}\n")

if __name__ == "__main__":
    main()
