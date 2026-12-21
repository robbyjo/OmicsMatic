# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify statistics from P111 Tables 9–13 and P042 method definitions. No downloads."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import subprocess
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from verify_roles import compare, require, sha, table as read_tsv


SOURCES = {
    "41588_2026_2738_MOESM4_ESM.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/41588_2026_2738_MOESM4_ESM.xlsx",
        "bytes": 6926871,
        "sha256": "64480b47403dbf14abef59631465e3798edef34f13adb304a500b6be4a84a8b1"
    },
    "P042.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/PMC12851938.1.xml",
        "bytes": 216875,
        "sha256": "f0afc65188e9145ff67bf07b2368a662d51fa8661da21a7cad0ea07e94230c9d"
    },
    "P111.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC13649571.1/PMC13649571.1.xml",
        "bytes": 244623,
        "sha256": "140c8cee46e8a0c1881595470505163db28aaab07eecdd41c52c1b16b995bc8c"
    }
}


def cells(path, name):
    """Read the cached values of a named sheet in the pinned workbook."""
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    rel = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

    def strings(node):
        return "".join(e.text or "" for e in node.iter(ns + "t"))

    with ZipFile(path) as z:
        shared = ([strings(e) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
                  if "xl/sharedStrings.xml" in z.namelist() else [])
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


GROUPS = ["CROSS", "ECX", "EOX", "FLOT", "NT"]
POLICIES = ["subs_ge8", "subs_gt8", "all_ge8", "all_gt8"]
FIELDS = ("gene_name n_syn n_mis n_non n_spl n_ind wmis_cv wnon_cv wspl_cv wind_cv "
          "pmis_cv ptrunc_cv pallsubs_cv pind_cv qmis_cv qtrunc_cv qallsubs_cv qind_cv pglobal_cv qglobal_cv").split()
# Manual transcription of Fig. 2a blue shading. The NMC ticks are a separate statistic.
FIGURE = {k: GROUPS for k in ["TP53", "NOTCH1", "NOTCH2", "FAT1", "PPM1D"]}
FIGURE.update({k: ["CROSS"] for k in ["HLA-B", "SPOP"]})
FIGURE.update({k: ["FLOT"] for k in ["EPHA2", "NFE2L2", "RAC1", "MTOR"]})


def execute(args, mode, source, dest):
    out = args.work/dest
    cmd = [args.java, "-jar", args.jar, "intogen", mode, "--dndscv", source,
           "--out", out]
    result = subprocess.run(cmd, cwd=args.work, capture_output=True, text=True)
    require(result.returncode == 0, f"Check {out}/WARNINGS.md and {result.stderr[-300:]}")
    return out


def read_groups(args):
    book = args.refs/"41588_2026_2738_MOESM4_ESM.xlsx"
    groups, controls = {}, {}
    for i, group in enumerate(GROUPS, 9):
        sheet = cells(book, "Table "+str(i))

        def row(index):
            return [sheet[c+str(index)] for c in "ABCDEFGHIJKLMNOPQRST"]

        require(row(1) == FIELDS, f"Unexpected Table {i} headers {row(1)}")
        records = [row(n) for n in range(2, 325)]
        path = args.work/(group+".tsv")
        table(path, FIELDS, records)
        data = {r[0]: dict(zip(FIELDS, r, strict=True)) for r in records}
        require(len(data) == 323 and "A325" not in sheet, f"Check Table {i} extent")
        if groups:
            require(data.keys() == groups[GROUPS[0]].keys(), f"Check {group} gene identities")
        groups[group] = data
        # Transfer test of P042 arithmetic only. This is not the P042 study population.
        out = execute(args, "roles", path, group)
        controls[group] = compare(path.read_bytes(), (out/"roles.tsv").read_bytes(), 323)
        require(not (out/"retained.tsv").read_text().splitlines()[1:], "Unexpected retained rows")
    return groups, controls


def eligibility(row):
    if float(row["qglobal_cv"]) >= .01:
        return [False]*4
    if int(row["n_syn"]) > 0:
        return [True]*4
    n = sum(int(row[k]) for k in ("n_mis", "n_non", "n_spl"))
    total = n + int(row["n_ind"])
    return [n >= 8, n > 8, total >= 8, total > 8]


def screen(args, groups):
    source = args.work/"grouped.tsv"
    table(source, ["group", *FIELDS], ([g, *r.values()] for g in GROUPS for r in groups[g].values()))
    out = execute(args, "p111-selection", source, "screen")
    rows = read_tsv((out/"selection.tsv").read_bytes(), ["group", *FIELDS[:6], "qglobal_cv", *POLICIES])
    patterns = read_tsv((out/"patterns.tsv").read_bytes(),
                        ["gene_name", "policy", "pattern", "passing_groups", "unknown_groups"])
    expected = {(g, gene): eligibility(row) for g, data in groups.items() for gene, row in data.items()}
    require(len(rows) == len(expected) == 1615, "Incomplete screen")
    counts = Counter()
    sensitive = []
    for row, ((g, gene), flags) in zip(rows, expected.items(), strict=True):
        require(row["group"] == g and row["gene_name"] == gene, "Selection key or order changed")
        require(all(row[k] == groups[g][gene][k] for k in FIELDS[1:6]+["qglobal_cv"]), "Inputs changed")
        if len(set(flags)) > 1:
            sensitive.append([g, gene])
        for key, flag in zip(POLICIES, flags, strict=True):
            require(row[key] == str(flag).lower(), f"Check {g} {gene} {key}")
            counts[key] += flag
    require(sensitive == [["EOX", "EEF1A1"]] and list(counts.values()) == [60, 59, 60, 60],
            "Check the eight-event boundary")
    remaining = {(r["gene_name"], r["policy"]): r for r in patterns}
    require(len(remaining) == len(patterns) == 1292, "Duplicated or missing patterns")
    comparison = []
    for gene in groups[GROUPS[0]]:
        entry = [gene, ",".join(FIGURE.get(gene, [])) or "NOT_DISPLAYED"]
        for i, key in enumerate(POLICIES):
            passing = [g for g in GROUPS if expected[g, gene][i]]
            pattern = {0: "NONE", 1: "ONE", 5: "ALL"}.get(len(passing), "SOME")
            obs = remaining.pop((gene, key))
            require(obs["pattern"] == pattern and obs["passing_groups"] == ",".join(passing)
                    and not obs["unknown_groups"], f"Check {gene} {key}")
            if gene in FIGURE:
                require(FIGURE[gene] == passing, f"Fig. 2a discrepancy for {gene} {key}")
            elif pattern in {"ALL", "ONE"}:
                require(gene == "PTEN" and passing == ["NT"], f"Unexpected extra gene {gene} {key}")
            entry.append(",".join(passing))
        if gene in FIGURE or gene in {"PTEN", "EEF1A1", "RPL22"}:
            comparison.append(entry)
    require(not remaining and len(comparison) == 14 and
            next(r[2:] for r in comparison if r[0] == "PTEN") == ["NT"]*4, "Check Fig. 2a comparison")
    table(args.work/"P111-comparison.tsv", ["gene_name", "Fig2a_shading", *POLICIES], sorted(comparison))
    q_counts = {g: sum(float(r["qglobal_cv"]) < .01 for r in groups[g].values()) for g in GROUPS}
    require(list(q_counts.values()) == [13, 7, 7, 18, 16], "Check q counts")
    return dict(rows=len(rows), decisions=4*len(rows), patterns=len(patterns), q_below_01=q_counts,
                eligible=dict(counts), sensitive=sensitive, figure_cells_per_policy=55,
                extra_single_group={"PTEN": "NT"}, figure_source="Manual transcription of Fig. 2a shading",
                figure_webp_sha256="5971e4a66612ba8ff7f4fe28c5975874f42ef630403e0ddcc6a05557be6f32e5")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["java", "jar", "work", "refs"]:
        parser.add_argument("--"+name, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    for path in [args.java, args.jar, *(args.refs/k for k in SOURCES)]:
        if not path.is_file():
            raise FileNotFoundError(2, "Missing prerequisite", str(path))
    for name, source in SOURCES.items():
        path = args.refs/name
        require(path.stat().st_size == source["bytes"] and sha(path) == source["sha256"],
                f"Restore the pinned {name}")
    for paper, i, phrases in [
            ("P042", 50, [r"\sqrt{2}", "wmis", "wnon"]), ("P042", 51, [">0.1", "<0.1"]),
            ("P042", 53, ["<0.10", "manually"]), ("P111", 12, ["eight or more"]),
            ("P111", 13, ["blue shading", "NMC"]), ("P111", 16, list(FIGURE)[:5]),
            ("P111", 62, ["<\u20090.01", "eight or fewer", "at least eight"])]:
        node = ET.parse(args.refs/(paper+".xml")).findall("./body//p")[i-1]
        require(all(s in "".join(node.itertext()) for s in phrases), f"Check {paper} paragraph {i}")
    args.work.mkdir(parents=True)
    jar = sha(args.jar)
    groups, controls = read_groups(args)
    report = dict(jar_sha256=jar, study_sha256=sha(Path(__file__)),
                  verifier_sha256=sha(Path(__file__).with_name("verify_roles.py")),
                  P042="Methods only. Original ratios, combined q and manual review unavailable.",
                  transfer_controls=controls, P111=screen(args, groups),
                  tables={f.name: sha(f) for f in sorted(args.work.glob("*.tsv"))})
    require(sha(args.jar) == jar, "JAR changed")
    (args.work/"study.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("WARNING. P042 method checks only. Supply original estimates before cohort interpretation.")
    print("WARNING. Check EOX EEF1A1 at eight substitutions and NT PTEN absent from Fig. 2a.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the sources and use a new directory.", file=sys.stderr)
        sys.exit(2)
