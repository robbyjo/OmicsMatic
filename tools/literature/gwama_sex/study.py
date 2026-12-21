# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay public GWAMA sex-stratified estimates from R035 and P074. No downloads."""
import argparse
import csv
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from verify import require, run, sha


SOURCES = {
    "41586_2025_8771_MOESM3_ESM.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/41586_2025_8771_MOESM3_ESM.xlsx",
        "bytes": 15556982,
        "sha256": "57a57ed7dad78efd60f002868f2b97a035bc10c546effe91ab4554c350761713"
    },
    "41588_2025_2417_MOESM4_ESM.xlsx": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/41588_2025_2417_MOESM4_ESM.xlsx",
        "bytes": 590401,
        "sha256": "af83d684706414faa7d86f00a6be42d4d742693a239caa7454845c8de2477e46"
    },
    "R035.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12119359.1/PMC12119359.1.xml",
        "bytes": 331286,
        "sha256": "291633c64026113423643d10c2c471846c0c0dc3a6105f8e47f063485476dce3"
    },
    "P074.xml": {
        "url": "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807872.1/PMC12807872.1.xml",
        "bytes": 252062,
        "sha256": "b6df843a644e0ce7341601dbb3dad54f840fffe0e23388ed0eddf0dfebffc09b"
    }
}


def cells(path, name):
    """Read the cached values of a named sheet in one of the two pinned workbooks."""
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


AXES = "trait marker ea nea".split()
ODDS = AXES + "cohort sex or lower95".split()
PV = {"p": "K", "male_p": "Y", "female_p": "AH", "p_diff": "AK", "p_het": "AL"}


def execute(args, name, scale, profile, *extra):
    dest = args.work/name
    run([args.java, "-jar", args.jar, "gwama-sex", "--input", args.work/(name+".tsv"),
         "--scale", scale, "--profile", profile, "--out", dest, *extra], args.work)
    with (dest/"results.tsv").open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def osteoarthritis(args):
    data = cells(args.refs/"41586_2025_8771_MOESM3_ESM.xlsx", "ST5")
    require("4 first variants" in data["A82"] and data["AK3"] == "sex_differentiated_P-value"
            and data["AL3"] == "sex_heterogeneity_P-value", "Check ST5 headers and annotation")
    axes, z, odds, paper = [], [], [], []
    for i in range(4, 81):
        def get(*cols):
            return [data[f"{col}{i}"] for col in cols]

        core = get("A", "B", "C", "D")
        axes.append(core)
        z.append(core + get("J", "X", "AG"))
        odds.append(core + ["summary", "M", *get("T", "V")])
        odds.append(core + ["summary", "F", *get("AC", "AE")])
        paper.append(dict(zip(PV, map(float, get(*PV.values())), strict=True)))
    table(args.work/"R035-z.tsv", AXES + ["z", "male_z", "female_z"], z)
    table(args.work/"R035-or.tsv", ODDS, odds)
    # Explicit sensitivity assumption. No numerical nominal threshold appears in paragraph 55.
    zfit = execute(args, "R035-z", "z", "r035", "--nominal-p", ".05")
    orfit = execute(args, "R035-or", "or", "r035", "--nominal-p", ".05")
    output, positives, opposite, over = [], [], [], []
    peaks = {"z": {}, "or": {}}
    for i, (key, p, a, b) in enumerate(zip(axes, paper, zfit, orfit, strict=True), 4):
        require([a[k] for k in AXES] == [b[k] for k in AXES] == key, f"Alleles or identity changed at {i}")
        discordant = float(data[f"X{i}"])*float(data[f"AG{i}"]) < 0
        if discordant:
            opposite.append(i)
        passes = (min(p["male_p"], p["female_p"]) <= 1.3e-8 and p["p_diff"] <= 1.3e-8
                  and p["p_het"] <= .0125 and (not discordant or max(p["male_p"], p["female_p"]) < .05))
        expected = "PASS" if passes else "FAIL"
        require(a["screen"] == b["screen"] == expected, f"Different decisions at ST5 row {i}")
        if passes:
            positives.append(i)
        values = [i, *key, i <= 7, discordant, expected]
        for name, col in PV.items():
            require(p[name] > 0, f"Check rounded P at {col}{i}")
            values.append(p[name])
            for method, fit in [("z", a), ("or", b)]:
                x = float(fit[name])
                relative = abs(x/p[name]-1)
                peaks[method][name] = max(peaks[method].get(name, 0), relative)
                if relative > .005:
                    over.append([method, col+str(i), relative])
                values.extend([x, relative])
        output.append(values)
    header = ["row", *AXES, "paper_new", "opposite", "screen"]
    for field in PV:
        header += [field+"_"+k for k in ["published", "z", "z_rel_error", "or", "or_rel_error"]]
    table(args.work/"R035-comparison.tsv", header, output)
    require(len(set(tuple(k[:2]) for k in axes)) == 77 and len(positives) == 44
            and set(range(4, 8)) <= set(positives), "Review ST5 decisions")
    require(all(row[0] == "or" and row[1] == "AK34" for row in over),
            f"Unexpected differences above 0.5% {over[:4]}")
    return dict(groups=len(axes), markers=len(set(k[1] for k in axes)), phenotypes=len(set(k[0] for k in axes)),
                reported_new_rows=[4, 5, 6, 7], nominal_assumption=.05, opposite_rows=opposite,
                positive_rows=positives, positives=len(positives), p_comparisons=len(axes)*len(PV)*2,
                largest_relative_errors=peaks, above_half_percent=over)


def stenosis(args):
    book = args.refs/"41588_2025_2417_MOESM4_ESM.xlsx"
    leads, strat, pair = (cells(book, key) for key in ["ST3", "ST6", "ST7"])
    ids = [leads[f"A{i}"] for i in range(256, 261)]
    require(len(set(ids)) == 5 and all(leads[f"C{i}"] == "CAS_M" for i in range(256, 261)),
            "Check sex-specific lead list")
    by_sex = {s: {} for s in ["CAS_M", "CAS_F"]}
    for i in range(4, 182):
        cohort = by_sex[strat[f"C{i}"]]
        marker = strat[f"A{i}"]
        require(marker not in cohort, f"Repeated ST6 marker at row {i}")
        cohort[marker] = i
    rs = pair["A4"]
    require(rs == "rs17805623" and rs in ids and all(name in by_sex["CAS_M"] for name in ids)
            and not set(ids).intersection(by_sex["CAS_F"]), "Check opposite-sex data availability")
    require(strat["E41"] == pair["E4"] and strat["G41"] == pair["G4"] and strat["A41"] == rs,
            "Male summary mismatch between ST6 and ST7")
    values = []
    for sex, column in [("M", "G4"), ("F", "J4")]:
        match = re.fullmatch(r"([\d.]+) \[([\d.]+)-([\d.]+)\]", pair[column])
        require(match is not None, f"Check confidence interval in ST7 {column}")
        values.append(["CAS", rs, pair["E4"], ".", "summary", sex, match[1], match[2]])
    table(args.work/"P074.tsv", ODDS, values)
    row, = execute(args, "P074", "or", "p074", "--effect-only", "true")
    p, actual = float(pair["L4"]), float(row["p_between"])
    require(row["marker"] == rs and p < .01 and actual < .01 and row["screen"] == "PASS",
            "Check P074 paired lead and cutoff")
    table(args.work/"P074-comparison.tsv", ["marker", "ST6_row", "reported_p", "reconstructed_p", "screen"],
          ([name, by_sex["CAS_M"][name], p, actual, row["screen"]] if name == rs else
           [name, by_sex["CAS_M"][name], "NA", "NA", "SKIP_MISSING_PAIR"] for name in ids))
    return dict(paired=rs, paper=p, reconstructed=actual, screen=row["screen"],
                missing_pairs=[x for x in ids if x != rs], paper_counts=[123, 43],
                ST6_counts=[len(v) for v in by_sex.values()])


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
    for source, i, phrase in [("R035.xml", 55, "0.0125"), ("P074.xml", 46, "0.01")]:
        node = ET.parse(args.refs/source).findall("./body//p")[i-1]
        require(phrase in "".join(node.itertext()), f"Check {source} paragraph {i}")
    args.work.mkdir(parents=True)
    report = dict(jar_sha256=sha(args.jar), study_sha256=sha(__file__),
                  verifier_sha256=sha(Path(__file__).with_name("verify.py")),
                  R035=osteoarthritis(args), P074=stenosis(args),
                  tables={f.name: sha(f) for f in sorted(args.work.glob("*.tsv"))})
    (args.work/"study.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print("WARNING. R035 uses a nominal cutoff assumption of 0.05. Inspect AK34 and do not infer novelty.")
    print("WARNING. P074 uses rounded odds and limits. Four sex pairs unavailable. Check the ST6 counts.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} and retry.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the sources and use a new directory.", file=sys.stderr)
        sys.exit(2)
