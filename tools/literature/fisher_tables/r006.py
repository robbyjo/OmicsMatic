#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify the two published multilevel Fisher comparisons in R006 Supplementary Table 8.

Python 3.11+ standard library. The workbook stays local. Only the two aggregate
tables go to the packaged CLI and R. The fixed workbook hash pins XML sheet order.
"""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ARTICLE = "https://doi.org/10.1038/s41588-024-01929-x"
SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx"
WORKBOOK = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
HEAD = "TABLE ROWS COLUMNS N P LOG_P OBSERVED_P LOG_OBSERVED_P STATUS".split()
R_CODE = r"""
x <- read.delim("counts.tsv", colClasses=c("character","character","character","integer"),
                check.names=FALSE, quote="", comment.char="")
cat("VERSION", as.character(getRversion()), as.character(packageVersion("stats")), sep="\t")
cat("\n")
for (id in unique(x$TABLE)) {
    z <- x[x$TABLE == id, ]
    tab <- xtabs(COUNT ~ ROW + COLUMN, data=z)
    fit <- stats::fisher.test(tab, alternative="two.sided", workspace=2000000L,
                              hybrid=FALSE, simulate.p.value=FALSE)
    lp <- sum(lfactorial(rowSums(tab))) + sum(lfactorial(colSums(tab))) -
          sum(lfactorial(tab)) - lfactorial(sum(tab))
    cat(id, sprintf("%.17g", fit$p.value), sprintf("%.17g", lp), sep="\t")
    cat("\n")
}
"""


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cells(data):
    with ZipFile(io.BytesIO(data)) as book:
        def xml(name):
            return ET.fromstring(book.read("xl/" + name + ".xml"))

        names = [s.get("name") for s in xml("workbook").iter(NS+"sheet")]
        require(names[7] == "supp table 8", "Unexpected worksheet order")
        shared = ["".join(n.text or "" for n in r.iter(NS+"t"))
                  for r in xml("sharedStrings").iter(NS+"si")]
        table = {}
        for c in xml("worksheets/sheet8").iter(NS+"c"):
            v = c.findtext(NS+"v")
            if v is not None:
                table[c.get("r")] = shared[int(v)] if c.get("t") == "s" else v
    require("two-sided Fisher" in table["A70"], "Check test definition at A70")
    require(table["D56"] == "--", "Unexpected protocol test")
    return table


def rounded(n, d):
    """Round a positive rational to the nearest integer with exact ties up."""
    return (2*n+d)//(2*d)


def extract(data):
    require(hashlib.sha256(data).hexdigest() == WORKBOOK, "Restore the unmodified R006 workbook")
    src = cells(data)
    groups = ["B", "C"]
    tables = []
    for start, end in [(28, 31), (50, 55)]:
        rows = range(start+1, end+1)
        caption = src["A"+str(start)]
        p_cell = "D"+str(start)
        table = dict(id="S8_"+p_cell, p_cell=p_cell, published=src[p_cell], caption=caption,
                     category_cells={f"A{i}": src[f"A{i}"].strip() for i in rows},
                     groups=[], percentage_discrepancies=[])
        for col in groups:
            limit = re.fullmatch(r"\(n=(\d+)\)", src[col+"3"].strip())
            require(limit, "Check column totals in row 3")
            n = int(limit[1])
            records = {}
            for i in rows:
                key = f"{col}{i}"
                match = re.fullmatch(r"(\d+)\s*\((\d+)\)", src[key].strip())
                require(match, "Check printed count and percentage at "+key)
                records[key] = dict(count=int(match[1]), printed_percent=int(match[2]))
            total = sum(r["count"] for r in records.values())
            require(0 < total <= n, "Inconsistent complete cases at "+p_cell)
            for key, r in records.items():
                r["computed_percent"] = rounded(100*r["count"], total)
                if r["computed_percent"] != r["printed_percent"]:
                    table["percentage_discrepancies"].append(key)
            table["groups"].append(dict(column=col, label=src[col+"2"], n_cell=col+"3",
                                        total=n, complete=total, missing=n-total, cells=records))
        table["counts"] = [[r["count"] for r in g["cells"].values()] for g in table["groups"]]
        table["n"] = sum(map(sum, table["counts"]))
        tables.append(table)
    return tables


def exact(counts):
    """Independent two-row integer arithmetic for a fixed margin pair."""
    first, second = counts
    totals = [a+b for a,b in zip(first,second,strict=True)]
    target = sum(first)
    observed = math.prod(math.comb(n,x) for n,x in zip(totals,first,strict=True))
    denominator = math.comb(sum(totals),target)
    masses = tail = visited = 0

    def visit(i, left, weight):
        nonlocal masses, tail, visited
        if i == len(totals)-1:
            w = weight * math.comb(totals[i],left)
            visited += 1
            masses += w
            if w <= observed:
                tail += w
            return
        least = max(0,left-sum(totals[i+1:]))
        for x in range(least,min(totals[i],left)+1):
            visit(i+1,left-x,weight*math.comb(totals[i],x))

    visit(0,target,1)
    require(masses == denominator, "Conditional probabilities did not sum to one")
    return dict(feasible_tables=visited, observed_p=observed/denominator, p=tail/denominator,
                observed_weight=str(observed), tail_weight=str(tail), denominator=str(denominator))


def run(cmd, directory, label):
    p = subprocess.run(cmd, cwd=directory, capture_output=True, timeout=180)
    detail = (p.stderr or p.stdout).decode(errors="replace")[-800:].strip()
    if p.returncode == 3:
        raise FileNotFoundError(f"{label} skipped. {detail}")
    require(p.returncode == 0, f"{label} exited {p.returncode}. {detail}")
    return p.stdout.decode("utf8")


def compare(tables, args):
    with tempfile.TemporaryDirectory(prefix="R006 Fisher ") as tmp:
        root = Path(tmp)
        counts = root/"counts.tsv"
        with counts.open("x", encoding="utf8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["TABLE", "ROW", "COLUMN", "COUNT"])
            for t in tables:
                for group in t["groups"]:
                    for cell, item in group["cells"].items():
                        writer.writerow([t["id"], group["column"], "r"+cell[1:], item["count"]])
        script = root/"reference.R"
        script.write_text(R_CODE, encoding="ascii")
        lines = run([args.rscript, "--vanilla", script], root, "R fisher.test").splitlines()
        tag, version, stats = lines[0].split("\t")
        require(tag == "VERSION" and len(lines) == len(tables)+1, "Unexpected R reference output")
        out = root/"java"
        run([args.java, "-jar", args.jar, "study-stats", "fisher-table", "--input", counts,
             "--out", out, "--no-config", "--no-log"], root, "OmicsMatic")
        require((out/"fisher.tsv").is_file(), "Missing fisher.tsv after Java execution")
        with (out/"fisher.tsv").open(encoding="utf8", newline="") as f:
            reader = csv.DictReader(f, delimiter="\t")
            require(reader.fieldnames == HEAD, "Unexpected Java result header")
            java = list(reader)
        require(len(java) == len(tables), "Java table count changed")

    for t, row, line in zip(tables, java, lines[1:], strict=True):
        name, r_p, r_log_obs = line.split("\t")
        require(name == row["TABLE"] == t["id"] and row["STATUS"] == "OK",
                "Unexpected table, order or status at "+t["id"])
        require((int(row["ROWS"]), int(row["COLUMNS"]), int(row["N"])) ==
                (2, len(t["counts"][0]), t["n"]), "Incorrect dimensions or N at "+name)
        ref = exact(t["counts"])
        t["exact"] = ref
        t["r"] = dict(p=float(r_p), log_observed_p=float(r_log_obs))
        t["java"] = {k.lower(): float(row[k]) for k in ("P", "LOG_P", "OBSERVED_P", "LOG_OBSERVED_P")}
        expected = dict(p=ref["p"], log_p=math.log(ref["p"]),
                        observed_p=ref["observed_p"], log_observed_p=math.log(ref["observed_p"]))
        for engine in ("r", "java"):
            for key, value in t[engine].items():
                require(math.isclose(value, expected[key], rel_tol=1e-10, abs_tol=0),
                        f"{engine} {key} disagrees with integer enumeration at {name}: "
                        f"{value} versus {expected[key]}")
        require(re.fullmatch(r"0\.\d\d", t["published"]), "Unexpected printed precision at "+name)
        hundredths = rounded(100*int(ref["tail_weight"]), int(ref["denominator"]))
        t["rounded"] = f"{hundredths//100}.{hundredths%100:02d}"
        t["publication_match"] = t["rounded"] == t["published"]
    return version, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "workbook", "rscript", "report"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Choose a fresh report path")
    for flag in ("java", "rscript", "jar", "workbook"):
        setattr(args, flag, getattr(args, flag).resolve(strict=True))
    pin = sha(args.jar)
    require(args.workbook.stat().st_size == 48703, "Unexpected workbook size. Restore the pinned R006 copy")
    tables = extract(args.workbook.read_bytes())
    version, stats = compare(tables, args)
    require(sha(args.jar) == pin and sha(args.workbook) == WORKBOOK, "JAR or workbook changed during comparison")
    discrepancies = [cell for t in tables for cell in t["percentage_discrepancies"]]
    discrepancies += [t["p_cell"] for t in tables if not t["publication_match"]]
    report = dict(status="PASS", article=ARTICLE, workbook=SOURCE, workbook_sha256=WORKBOOK,
                  jar_sha256=pin, r_version=version, stats_version=stats, worksheet="supp table 8",
                  method_cell="A70", tables=tables, discrepancies=discrepancies,
                  reference="stats::fisher.test with hybrid=FALSE and simulate.p.value=FALSE",
                  decision="Two-sided conditional tail includes integer weights up to the observed weight.",
                  rounding="Nearest hundredth for printed P and nearest whole percent for frequencies. Ties round up.",
                  scope="Published multilevel categorical tests only. Protocol D56 has no published P.",
                  warnings=["Use the reported counts. Missing observations are excluded separately for each comparison."])
    if discrepancies:
        report["warnings"].append("Check differences from printed cells "+", ".join(discrepancies))
    with args.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. Both Java and R agree with exact enumeration for the two R006 multilevel tables.")
    for warning in report["warnings"]:
        print("WARNING.", warning)


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as error:
        print("SKIP3.", error, "Supply accessible paths to Java, the JAR, the original workbook, Rscript and a writable report directory.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, IndexError, subprocess.SubprocessError) as error:
        print("FAIL2.", error, "Check the source and runtime versions and retry with a new report.", file=sys.stderr)
        sys.exit(2)
