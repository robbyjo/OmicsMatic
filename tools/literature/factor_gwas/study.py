# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native EFA with P150 and audit the admissibility of the P035 inputs."""
import argparse
import csv
import json
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import verify as v


SOURCES = {
    "41588_2024_1933_MOESM4_ESM.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx",
        "bytes": 4480900,
        "sha256": "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"
    },
    "41588_2024_1933_Fig1_HTML.jpg": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_Fig1_HTML.jpg",
        "bytes": 146054,
        "sha256": "b8f85f861df37306dcc3190fd3bde84450ac6196657af250a2c9496ccb4706a9"
    },
    "factanal-4.0.5.R": {
        "url": "https://svn.r-project.org/R/tags/R-4-0-5/src/library/stats/R/factanal.R",
        "bytes": 12179,
        "sha256": "f165b47e0056f253139c770de0ee1478698d7c37e41e6be71fc6fdbc3fb9b89c"
    },
    "41586_2025_9820_MOESM3_ESM.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx",
        "bytes": 3271298,
        "sha256": "fd849f24da3744d8a57c40b16fb5afb6e1968d33a68544aa1c548c1509a6d765"
    },
    "P035.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12779569.1/PMC12779569.1.xml",
        "bytes": 624275,
        "sha256": "10aa594789c55d0c3a1a2700463dbacaccf945c49458aa0d7d78dca230b257e1"
    },
    "P150.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/PMC11549047.1.xml",
        "bytes": 236988,
        "sha256": "4c0034dab25c088fac21ec8e9ce629d76f79665046059e36bd7053bab6777f91"
    }
}

TRAITS = "BMI WC HDL TG FG T2D HTN".split()
# P150 Figure 1a upper triangle in figure order BMI WC FG T2D HTN HDL TG.
# HDL is already reversed. Lower triangle = standard errors, diagonal = heritability.
UPPER = [[.901, .302, .549, .354, .413, .345], [.288, .597, .347, .465, .413],
         [.646, .221, .230, .192], [.433, .489, .524], [.271, .267], [.647], []]


def cells(path, name):
    """Read the cached values of a named sheet in one of the two pinned workbooks."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

    def strings(node):
        return "".join(e.text or "" for e in node.iter(ns + "t"))

    with ZipFile(path) as z:
        shared = [strings(e) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        links = {e.get("Id"): e.get("Target")
                 for e in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        sheets = ET.fromstring(z.read("xl/workbook.xml")).iter(ns + "sheet")
        key, = [links[e.get(rel)] for e in sheets if e.get("name") == name]
        doc = ET.fromstring(z.read("xl/" + key.removeprefix("/xl/")))
        result = {}
        for cell in doc.iter(ns + "c"):
            val = cell.findtext(ns + "v")
            if cell.get("t") == "s":
                val = shared[int(val)]
            if cell.get("t") == "inlineStr":
                val = strings(cell)
            if val:
                result[cell.get("r")] = val
        return result


def table(path, header, records):
    with path.open("x", encoding="utf-8", newline="") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(records)


def inputs(root, refs):
    def correlation(i, j):
        return 1 if i == j else UPPER[min(i, j)][abs(i-j)-1]

    order = [0, 1, 5, 6, 2, 3, 4]
    table(root/"P150.tsv", ["trait", *TRAITS],
          ([name, *(correlation(i, j) for j in order)] for name, i in zip(TRAITS, order)))
    book = refs/"41586_2025_9820_MOESM3_ESM.xlsx"
    data = cells(book, "Suppl. Table 1")
    names = [data[f"A{i}"] for i in range(20, 34)]
    cols = "BCDEFGHIJKLMNO"
    v.require(names == [data[k+"19"] for k in cols] and len(set(names)) == 14, "P035 trait axes")
    values = [[float(data[f"{k}{i}"].split()[0]) for k in cols] for i in range(20, 34)]
    v.require(all(values[i][i] == 1 and values[i] == list(col)
                  for i, col in enumerate(zip(*values))), "P035 matrix mismatch")
    table(root/"P035.tsv", ["trait", *names], ([n, *row] for n, row in zip(names, values)))
    source = cells(book, "Suppl. Table 3")
    v.require("even chromosome" in source["A17"], "P035 partition")
    assigned = {source[f"A{i}"]: [j for j, k in enumerate("BCDEF", 1) if float(source[f"{k}{i}"]) > .3]
                for i in range(3, 17)}
    v.require(set(assigned) == set(names), "P035 trait join")
    table(root/"P035-assignments.tsv", ["trait", "published_factors_above_0.3"],
          ([n, ",".join(map(str, assigned[n]))] for n in names))
    return assigned


# Run only the hash-checked R file. Preserve its original raw rotation convention
# separately from the signed and sorted axes returned by recent stats releases.
HISTORICAL = r"""
args <- commandArgs(TRUE)
mat <- as.matrix(read.delim("P150.tsv", row.names=1))
e <- new.env(parent=asNamespace("stats"))
sys.source(args[1], envir=e)
phi <- lapply(2:3, function(k) {
    fit <- e$factanal(covmat=mat, factors=k, rotation="promax")
    stopifnot(fit$converged)
    p <- tcrossprod(solve(fit$rotmat))
    p[upper.tri(p)]
})
ctrl <- as.matrix(read.delim("P035.tsv", row.names=1))
stopifnot(inherits(try(chol(ctrl), silent=TRUE), "try-error"))
cat(sprintf("%.17g", c(min(eigen(ctrl, symmetric=TRUE)$values), unlist(phi))))
"""


def study150(root, refs, java, raw):
    book = refs/"41588_2024_1933_MOESM4_ESM.xlsx"
    kmo, efa = [cells(book, name) for name in ("ST.5", "ST.6")]
    v.require([efa[f"A{i}"] for i in range(6, 13)] == TRAITS, "P150 trait axis")
    result, diffs, suppressed = [], {}, []

    def compare(kind, tab, address, actual):
        target = float(tab[address])
        delta = float(actual) - target
        result.append([kind, address, target, actual, delta])
        diffs[kind] = max(diffs.get(kind, 0), abs(delta))

    overall = v.rows(java/"kmo.tsv")
    v.require(len(overall) == 8, "KMO size")
    for col, row in zip("BCDEFGHI", overall):
        v.require(row["trait"] == kmo[col+"4"].replace("Overall", "overall"), "KMO label")
        compare("ST5_msa", kmo, col+"5", row["msa"])
    phi, wins = [], {}
    for k, (cols, u) in enumerate([("B", "C"), ("DE", "F"), ("GHI", "J")], 1):
        folder = java/f"factor-{k}"
        load = v.rows(folder/"loadings.tsv")
        v.require([row["trait"] for row in load] == TRAITS, "Loading order")
        for i, row in enumerate(load, 6):
            compare("ST6_uniqueness", efa, u+str(i), row["uniqueness"])
            for j, col in enumerate(cols, 1):
                address = col+str(i)
                if efa[address] == "-":
                    suppressed.append(address)
                else:
                    compare("ST6_loading", efa, address, row[f"Factor{j}"])
        var = v.rows(folder/"variance.tsv")
        wins[k] = [i for i, row in enumerate(var, 1) if float(row["proportion"]) > .15]
        for col, row in zip(cols, var):
            compare("ST6_proportion", efa, col+"13", row["proportion"])
            compare("ST6_cumulative", efa, col+"14", row["cumulative"])
        aligned = v.rows(folder/"phi.tsv")
        for j, col in enumerate(cols):
            for i in range(j):
                cell = col+str(i+18)
                hist, paper = next(raw), float(efa[cell])
                phi.append([k, cell, paper, hist, hist-paper, aligned[i][f"Factor{j+1}"]])
    table(root/"P150-differences.tsv", ["measurement", "cell", "paper", "java", "java_minus_paper"], result)
    table(root/"P150-phi.tsv", ["factors", "cell", "paper", "raw_R405", "raw_minus_paper", "aligned_java"], phi)
    v.require(len(phi) == 4 and max(diffs.values()) < .01 and wins[3] == [1, 2, 3],
              "Inspect differences against the rounded P150 source")
    return dict(comparisons=len(result), max_differences=diffs, suppressed_loadings=suppressed,
                kmo=float(overall[0]["msa"]), paper_kmo=float(kmo["B5"]), text_kmo=.73,
                above_15_percent=wins, cumulative=float(var[-1]["cumulative"]), paper_cumulative=float(efa["I14"]),
                historical_phi_within_rounding=all(abs(r[4]) <= .0005 for r in phi),
                lower_bounds=[int(m["at_lower"]) for m in v.rows(java/"models.tsv")])


def main():
    import subprocess

    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "refs", "work"):
        parser.add_argument("--"+key, required=True, type=Path)
    args = parser.parse_args()
    refs, root = args.refs.resolve(), args.work.resolve()
    for path in [args.java, args.jar, args.rscript, v.REF, *(refs/name for name in SOURCES)]:
        if not path.is_file():
            raise FileNotFoundError(2, "Missing prerequisite", str(path))
    for name, source in SOURCES.items():
        path = refs/name
        v.require(path.stat().st_size == source["bytes"] and v.sha(path) == source["sha256"],
                  f"Restore the pinned {name}")
    for paper, idx, text in [("P035", 38, "even chromosomes"), ("P150", 8, "0.73"),
                             ("P150", 59, "Promax rotation")]:
        paragraph = ET.parse(refs/(paper+".xml")).findall("./body//p")[idx-1]
        v.require(text in "".join(paragraph.itertext()), f"Review {paper} paragraph {idx}")
    root.mkdir(parents=True)
    assigned = inputs(root, refs)
    probe = subprocess.run([args.rscript.resolve(), "--vanilla", "-", refs/"factanal-4.0.5.R"],
                           input=HISTORICAL.encode(), cwd=root, capture_output=True, timeout=120)
    v.require(probe.returncode == 0, f"Historical R probe failed. {probe.stderr[-400:]!r}")
    minimum, *raw = map(float, probe.stdout.split())
    v.require(minimum < -.03 and len(raw) == 4, "P035 admissibility or historical Phi mismatch")
    cmd = [args.java, "-jar", args.jar, "r-stats", "factor"]
    for rotation in ("varimax", "promax"):
        dest = root/("P035-"+rotation)
        v.run([*cmd, "--input", root/"P035.tsv", "--factors", "2,3,4,5", "--rotation", rotation,
               "--out", dest], expected=2)
        warning = (dest/"WARNINGS.md").read_text(encoding="utf-8")
        v.require("positive-definite" in warning and not (dest/"models.tsv").exists(),
                  "Indefinite matrix must fail without models")
    ref, dest = root/"P150-r", root/"P150-java"
    version = v.reference(args.rscript, root/"P150.tsv", [1, 2, 3], "promax", None, .005, ref)
    v.run([*cmd, "--input", root/"P150.tsv", "--factors", "1,2,3", "--rotation", "promax", "--out", dest])
    report = dict(jar_sha256=v.sha(args.jar), study_sha256=v.sha(__file__), verifier_sha256=v.sha(v.__file__),
                  reference_sha256=v.sha(v.REF), r_version=version, comparison=v.compare(dest, ref),
                  P035=dict(all_genome_min_eigenvalue=minimum, rejected=["varimax", "promax"],
                            even_chromosome_fit="pending", assignments=sum(map(len, assigned.values())),
                            cross_loadings={n: x for n, x in assigned.items() if len(x) > 1}),
                  P150=study150(root, refs, dest, iter(raw)),
                  tables={f.name: v.sha(f) for f in sorted(root.glob("*.tsv"))})
    (root/"study.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("WARNING. P035 rejected the whole-genome matrix as expected. Supply the even-chromosome matrix.")
    print("WARNING. P150 uses rounded inputs. Inspect uniqueness bounds and the two Phi conventions.")
    if not report["P150"]["historical_phi_within_rounding"]:
        print("WARNING. Historical signs or ordering differ. Check R and platform details before interpreting Phi.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} before repeating the comparison.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the pinned sources and use a new work directory.", file=sys.stderr)
        sys.exit(2)
