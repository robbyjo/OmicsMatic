#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a local JAR against the human MesKit example, R and public P042 aggregates."""
import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

SOURCES = {
    "P042.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx",
                  "ade8a1ca6d097a05da45531caec534620cbb61b0d26201dfb63337136b1d4888"),
    "CRC_HZ.maf": ("https://raw.githubusercontent.com/bioc/MesKit/508bb658848a0853e694e25ca20cdaca722b6d25/inst/extdata/CRC_HZ.maf",
                   "0edf2075b9415490e062ddfe10b371e52748e451bfc509faefb21e7ee4787f8f"),
}
# https://bioc.r-universe.dev/MesKit/doc/MesKit.html section 6.1.1
PUBLISHED = dict(zip(
    [f"V402_{site}_{i}" for site in ("BM", "P") for i in range(1, 5)],
    ["123.550", "105.900", "101.664", "108.724", "80.191", "99.897", "100.515", "92.337"],
))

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

def vafs(maf, out):
    lines = [("sample", "series", "locus", "tumor_vaf")]
    unique = set()
    for r in read(maf):
        sample = r["Tumor_Sample_Barcode"]
        key = tuple(r[k] for k in ("Chromosome", "Start_Position", "End_Position",
                                    "Reference_Allele", "Tumor_Seq_Allele2"))
        check((sample, key) not in unique, "duplicate example key")
        unique.add((sample, key))
        locus = f"row{len(unique)}"
        lines.append((sample, "all", locus, r["VAF"]))
        # MesKit readMaf calls validMaf, which removes VAF equal to zero.
        if Decimal(r["VAF"]) != 0:
            lines.append((sample, "MesKit", locus, r["VAF"]))
    check(len(unique) == 38337 and len(lines) == 52617, "reference selection")
    write(out / "prepared.tsv", lines)

def categorical(book, out):
    one, seven, twelve = [sheet(book, i) for i in (1, 7, 12)]
    check(Counter(r.get("AQ") for r in twelve if r.get("AQ") in {"Yes", "No"}) ==
          {"Yes": 45, "No": 1319}, "ST12 membership")
    for r, keys in [(one[2], "XY"), (seven[2], "BC")]:
        check([r[k].replace(" ", "") for k in keys] == ["MATH≥40(n=22)", "MATH<40(n=23)"], "header")
    blocks = [
        ("ST1_stage", one, "XYZ", 37, 9, "Initial clinical stage (at the time of diagnosis)"),
        ("ST7_stage", seven, "BCD", 4, 9, "Initial clinical stage"),
        ("surgery", seven, "BCD", 14, 3, "Curative surgery"),
        ("recruitment", seven, "BCD", 18, 2, "Recruitment type"),
        ("biopsy", seven, "BCD", 21, 2, "Biopsy site"),
        ("TP53", seven, "BCD", 24, 2, "TP53 mutation"),
        ("HRD", seven, "BCD", 27, 2, "Homologous recombination deficiency"),
    ]
    cells = [("TABLE", "ROW", "COLUMN", "COUNT")]
    reported = {}
    for name, source, cols, i, n, label in blocks:
        check(source[i]["A"].strip() == label, "row label " + name)
        totals = [0, 0]
        for j, row in enumerate(source[i+1:i+n+1], 1):
            for k, col in enumerate(cols[:2]):
                count = int(row[col].split()[0])
                totals[k] += count
                cells.append((name, "level" + str(j), ("high", "low")[k], count))
        check(totals == ([23, 22] if name == "ST7_stage" else [22, 23]), "printed margins")
        reported[name] = dict(high=totals[0], low=totals[1], published=round(float(source[i][cols[2]]), 3))
    write(out / "counts.tsv", cells)
    return reported

REFERENCE = r"""
options(digits=17)
v <- read.delim("prepared.tsv", stringsAsFactors=FALSE)
x <- split(v, list(v$sample, v$series), drop=TRUE)
a <- do.call(rbind, lapply(x, function(d) {
    y <- d$tumor_vaf
    m <- median(y)
    data.frame(sample=d$sample[1], series=d$series[1], loci=length(y), median_vaf=m,
               raw_mad=mad(y,constant=1), scaled_mad=mad(y),
               math=if (m==0) NA_real_ else 100*mad(y)/m)
}))
write.table(a,"reference.tsv",quote=FALSE,row.names=FALSE,sep="\t",na="-")
z <- read.delim("counts.tsv", stringsAsFactors=FALSE)
p <- vapply(split(z,z$TABLE), function(d) {
    tab <- xtabs(COUNT ~ ROW + COLUMN, data=d)
    fisher.test(tab[rowSums(tab)>0,,drop=FALSE], alternative="two.sided")$p.value
}, numeric(1))
a <- xtabs(COUNT ~ ROW + COLUMN, data=subset(z,TABLE=="ST1_stage"))
diagnostic <- suppressWarnings(chisq.test(a[rowSums(a)>0,,drop=FALSE], correct=FALSE))
write.table(data.frame(p=diagnostic$p.value,small=sum(diagnostic$expected<5),cells=length(diagnostic$expected)),
            "stage-check.tsv",quote=FALSE,row.names=FALSE,sep="\t")
write.table(data.frame(id=names(p),p=unname(p)),"fisher-r.tsv",quote=FALSE,row.names=FALSE,sep="\t")
"""

def index(rows, fields):
    result = {tuple(r[k] for k in fields): r for r in rows}
    check(len(result) == len(rows), "duplicate row")
    return result

def compare_scores(reference, output, totals):
    key = ("sample", "series")
    expected, actual = index(reference, key), index(output, key)
    check(expected.keys() == actual.keys() and len(expected) == 114, "sample and series")
    counts = defaultdict(Counter)
    published = {}
    errors = []
    for (sample, series), truth in expected.items():
        result = actual[sample, series]
        check(result["loci"] == truth["loci"] and result["missing_values"] == "0", "coverage")
        check(result["cutoff"] == "40", "cutoff")
        for col in ("median_vaf", "raw_mad", "scaled_mad", "math"):
            if truth[col] == "-":
                check(result[col] == "-", "undefined estimate")
            else:
                error = abs(float(truth[col]) - float(result[col]))
                check(error < 1e-10, col)
                errors.append(error)
        if truth["math"] == "-":
            group, state = "UNRESOLVED", "ZERO_MEDIAN"
        else:
            group, state = ("HIGH" if float(truth["math"]) >= 40 else "LOW"), "COMPUTED"
            counts[series]["equal"] += int(float(truth["math"]) == 40)
        check((result["group"], result["status"]) == (group, state), "group or status")
        counts[series][group] += 1
        if series == "MesKit" and sample in PUBLISHED:
            published[sample] = format(Decimal(result["math"]), ".3f")
    check(published == PUBLISHED, "vignette")
    check(len(totals) == 2 and {t["series"] for t in totals} == set(counts), "summary groups")
    for t in totals:
        c = counts[t["series"]]
        check(t["samples"] == "57" and t["cutoff"] == "40", "summary size")
        for target, source in (("low", "LOW"), ("high", "HIGH"), ("equal_in_high", "equal"),
                               ("unresolved", "UNRESOLVED")):
            check(int(t[target]) == c[source], "summary count")
    check(counts["all"]["UNRESOLVED"] == 44 and counts["MesKit"]["UNRESOLVED"] == 0, "sensitivity")
    return dict(input_rows=38337, selected_rows=14279, sample_series=len(actual), scored=70,
                zero_median=44, vignette_matches=len(published), numeric_checks=len(errors),
                max_absolute_error=round(max(errors), 14))

def compare_tables(reported, reference, observed):
    expected, actual = index(reference, ["id"]), index(observed, ["TABLE"])
    check(expected.keys() == actual.keys() == {(k,) for k in reported}, "table names")
    for (k,), r in actual.items():
        p = float(r["P"])
        check(r["STATUS"] == "OK" and int(r["N"]) == 45, "exact test status")
        check(abs(float(expected[(k,)]["p"]) - p) < 1e-11, "R comparison")
        same = round(p, 3) == reported[k]["published"]
        check(same == (k != "ST1_stage"), "published comparison")
        reported[k].update(fisher_two_sided=p, matches_to_three_places=same)
    return reported

def run(args):
    source = args.source.resolve()
    out = args.out.resolve()
    for name, (_, digest) in SOURCES.items():
        check(hashlib.sha256((source / name).read_bytes()).hexdigest() == digest, "check " + name)
    out.mkdir(parents=True, exist_ok=False)
    vafs(source / "CRC_HZ.maf", out)
    tables = categorical((source / "P042.xlsx").read_bytes(), out)
    (out / "check.R").write_text(REFERENCE, encoding="utf-8")
    subprocess.run([args.rscript, "--vanilla", "check.R"], cwd=out, check=True)
    for tool, op, data, name in [("p042-somatic-qc", "math", "prepared.tsv", "scores"),
                                  ("study-stats", "fisher-table", "counts.tsv", "tests")]:
        subprocess.run([args.java, "-jar", str(args.jar.resolve()), tool, op, "--input", data,
                        "--out", name, "--no-config", "--no-log"], cwd=out, check=True)
        check(json.loads((out / name / "analysis-status.json").read_text())["exit_code"] == 0, name)
    metrics = compare_scores(read(out / "reference.tsv"), read(out / "scores/scores.tsv"),
                             read(out / "scores/summary.tsv"))
    values = compare_tables(tables, read(out / "fisher-r.tsv"), read(out / "tests/fisher.tsv"))
    diagnostic = read(out / "stage-check.tsv")[0]
    check(round(float(diagnostic["p"]), 3) == values["ST1_stage"]["published"], "Pearson sensitivity")
    values["ST1_stage"].update(Pearson_sensitivity=float(diagnostic["p"]),
                               expected_below_five=int(diagnostic["small"]), cells=int(diagnostic["cells"]))
    print("WARNING. P042 Figure 5a and the supplement disagree. Confirm group assignments.")
    print("WARNING. MesKit validates the calculation only. CancerVision was skipped.")
    return dict(reference=metrics, fisher=values, ST12_eligible=45,
                published_high_low=dict(Figure5a=[18, 27], ST1_ST7_headers=[22, 23], ST7_stage_counts=[23, 22]),
                original_cancervision_executed=False, original_scores_reconstructed=False)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "source", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    try:
        result = run(args)
        report = json.dumps(result, indent=2, allow_nan=False) + "\n"
        (args.out / "results.json").write_bytes(report.encode())
        print(report)
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Restore Java, R and both source files. Missing {exc.filename}\n")
    except (OSError, ValueError, subprocess.CalledProcessError, KeyError, IndexError) as exc:
        parser.exit(2, f"FAIL2. Check pinned files and versions. Discard this run and retry in a new directory. {exc}\n")

if __name__ == "__main__":
    main()
