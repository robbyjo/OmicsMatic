#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare published S-LDSC tables, base R and the native CLI. Python 3.10+ stdlib."""
import argparse
import csv
import hashlib
import io
import json
import math
import subprocess
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"
SOURCES = {
    "liver": ("PMC12805840.2/mmc2.xlsx", 5884547,
              "8356c2002059073faca89831181c8dc60d87857ebd408fe1021a7fabc15f73eb"),
    "cartilage": ("PMC11639091.1/mmc10.xlsx", 11937,
                  "80c02a73ff8d9cc5094abfa97c7a6e44cf370b20e34953028b16563bc5453ae3"),
    "thyroid": ("PMC13447099.1/41588_2026_2704_MOESM4_ESM.xlsx", 681872,
                "57ddbd9a9dcfb5a97d47d4e6fb6f26b7eadd1d6c5598572ca3fdcabf6ad4660a"),
    "table2": ("PMC13447099.1/PMC13447099.1.xml", 219709,
               "1f1d4b8eb03a53709a11d3296915ed22763c2cc953b307cbdb5bdc31a925adb5"),
}
FIELDS = ("family", "family_size", "trait", "annotation", "coefficient", "coefficient_se",
          "coefficient_z", "coefficient_p", "enrichment_p")


def require(condition, hint):
    if not condition:
        raise ValueError(hint)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def fetch(key):
    suffix, size, digest = SOURCES[key]
    url = BASE + suffix
    with urllib.request.urlopen(url, timeout=90) as response:
        data = response.read(size + 1)
    require(len(data) == size and hashlib.sha256(data).hexdigest() == digest,
            f"Source changed. Review {url} before updating the comparison")
    return data


def sheet(data, name):
    # Only these checksum-pinned workbooks. No spreadsheet engine or macro execution.
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        def xml(file):
            return ET.fromstring(z.read("xl/" + file + ".xml"))

        names = [s.get("name") for s in xml("workbook").findall(".//{*}sheet")]
        tab = xml(f"worksheets/sheet{names.index(name) + 1}")
        texts = (["".join(t.itertext()) for t in xml("sharedStrings")]
                 if "xl/sharedStrings.xml" in z.namelist() else [])
        fonts = [f.find("{*}b") is not None for f in xml("styles").find("{*}fonts")]
        styles = [fonts[int(s.get("fontId", "0"))] for s in xml("styles").find("{*}cellXfs")]
        result, bold = {}, set()
        for c in tab.findall(".//{*}c"):
            v, ref = c.findtext("{*}v"), c.get("r")
            if c.get("t") == "inlineStr":
                v = "".join(c.itertext())
            if v is not None:
                result[ref] = texts[int(v)] if c.get("t") == "s" else v
                if styles[int(c.get("s", "0"))]:
                    bold.add(ref)
        return result, bold


def at(tab, n, cols):
    return [tab[f"{c}{n}"] for c in cols]


def prepare():
    liver, _ = sheet(fetch("liver"), "S11 LDSC")
    require(at(liver, 3, "ACIJMNO") == ["celltype", "trait_ID", "Enrichment_p", "Enrichment_q",
            "Coefficient_z.score", "Coefficient_p", "Coefficient_q"], "Check liver columns")
    lrows, lq, eq = [], [], []
    for n in range(4, 4222):
        cell, trait, ep, eadj, beta, se, z, p, adj = at(liver, n, "ACIJKLMNO")
        lrows.append(("liver", 4218, trait, cell, beta, se, z, p, ep))
        lq.append(float(adj))
        eq.append(float(eadj))
    require(len({r[2] for r in lrows}) == 703 and len({r[3] for r in lrows}) == 6
            and "A4222" not in liver, "Check liver grid")

    cartilage, _ = sheet(fetch("cartilage"), "Partition_heritability_LDSC_res")
    require(at(cartilage, 1, "AGKL") == ["Category", "Enrichment_p", "trait", "FDR"],
            "Check cartilage columns")
    crows, cq = [], []
    for n in range(2, 20):
        category, ep, trait, adj = at(cartilage, n, "AGKL")
        crows.append(("modules", 18, trait, category, "", "", "", "", ep))
        cq.append(float(adj))
    require(len({r[2] for r in crows}) == 3 and len({r[3] for r in crows}) == 6
            and "A20" not in cartilage, "Check module grid")

    thyroid = fetch("thyroid")
    trows, marked = [], {}
    for name, family, first, size, pcol in [("ST13", "broad", 7, 8, "D"), ("ST13", "immune", 19, 11, "D"),
                                            ("ST14", "DICE", 6, 15, "E")]:
        tab, bold = sheet(thyroid, name)
        require(tab[f"{pcol}{first-1}"].strip() == "Coefficient P", "Check thyroid columns")
        marked[family] = []
        for n in range(first, first + size):
            cell, beta, se, p = at(tab, n, "ABC" + pcol)
            if f"{pcol}{n}" in bold:
                marked[family].append(cell)
            z = tab[f"D{n}"] if family == "DICE" else ""
            trows.append((family, size, "HT", cell, beta, se, z, p, ""))
    tab2 = ET.fromstring(fetch("table2")).find(".//table-wrap[@id='Tab2']")
    trs = tab2.findall(".//tr")
    require(len(trs) == 17 and "".join(trs[0][-1].itertext()) == "Coefficient P", "Check Table 2")
    for tr in trs[1:]:
        cell, *numeric = ["".join(e.itertext()) for e in tr]
        beta, se, p = ["".join(v.split()).replace("−", "-").replace("×10", "e") for v in numeric]
        trows.append(("Table2", 16, "HT", cell, beta, se, "", p, ""))
    return [
        ("P187-z", lrows, "z", "bh", lq),
        ("P187-coefficient", lrows, "coefficient", "bh", lq),
        ("P187-enrichment", lrows, "enrichment", "bh", eq),
        ("P182-enrichment", crows, "enrichment", "bh", cq),
        ("P162-reported", trows, "coefficient-p", "bonferroni", []),
        ("P162-coefficient", trows, "coefficient", "bonferroni", []),
        ("P162-DICE-z", [r for r in trows if r[0] == "DICE"], "z", "bonferroni", []),
    ], marked


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def compare(args, ref, name, records, test, correction, published):
    inp = args.out / (name + ".tsv")
    rd = args.out / (name + ".R.tsv")
    out = args.out / name
    with inp.open("x", newline="", encoding="utf-8") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(FIELDS)
        w.writerows(records)
    version = subprocess.check_output([args.rscript, "--vanilla", ref, inp, test, correction, rd], text=True)
    cmd = [args.java, "-jar", args.jar, "ldsc-tools", "annotations", "--input", inp, "--test", test,
           "--correction", correction, "--out", out]
    subprocess.run(cmd, check=True)
    require(json.loads((out / "analysis-status.json").read_text())["exit_code"] == 0, name)
    j, r = rows(out / "tests.tsv"), rows(rd)
    require(len(j) == len(r) == len(records), name)
    errors = {}
    counts = {}
    mismatch = []
    for i, (row, jr, rr) in enumerate(zip(records, j, r)):
        require(all(jr[k] == str(v) for k, v in zip(FIELDS[:4], row)), f"{name} row {i} identity")
        p, adj = float(jr["p"]), float(jr["adjusted_p"])
        for k, source in [("p", "p"), ("log_p", "lp"), ("adjusted_p", "adj")]:
            a, b = float(jr[k]), float(rr[source])
            require(math.isclose(a, b, rel_tol=1e-11, abs_tol=1e-30), f"{name} row {i} R {k}: {a} vs {b}")
            errors[k] = max(errors.get(k, 0), abs(a - b))
        require((jr["significant"] == "true") == (float(rr["adj"]) < .05) == (adj < .05),
                f"{name} row {i} R decision")
        group = counts.setdefault(row[0], dict(tests=0, significant=0, nominal=0))
        group["tests"] += 1
        group["significant"] += int(adj < .05)
        group["nominal"] += int(p < .05)
        if test in ("z", "coefficient"):
            diff = abs(p - float(row[7]))
            errors["published_p"] = max(errors.get("published_p", 0), diff)
            if name != "P162-coefficient":
                require(diff < 1e-11, f"{name} row {i} reported p")
            if correction == "bonferroni" and (float(row[7]) * row[1] < .05) != (adj < .05):
                mismatch.append(i + 1)
        if published:
            diff = abs(adj - published[i])
            errors["published_adjusted"] = max(errors.get("published_adjusted", 0), diff)
            require(diff < 1e-10, f"{name} row {i} reported q: {adj} vs {published[i]}")
            if (published[i] < .05) != (adj < .05):
                mismatch.append(i + 1)
    require(not mismatch, f"Review decisions {name} {mismatch}")
    require({s["family"]: int(s["significant"]) for s in rows(out / "families.tsv")}
            == {k: v["significant"] for k, v in counts.items()}, name)
    return dict(rows=len(j), families=counts, max_abs_errors=errors, published_q_checks=len(published),
                r=version.strip(), decision_mismatches=mismatch, input_sha256=sha(inp),
                results_sha256=sha(out / "tests.tsv"), summary_sha256=sha(out / "families.tsv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if not args.jar.is_file():
        raise FileNotFoundError(args.jar)
    args.out.mkdir(parents=True, exist_ok=False)
    ref = Path(__file__).with_name("reference.R")
    cases, marked = prepare()
    dice = cases[-1][1]
    exact = [r[3] for r in dice if float(r[7]) < .05 / 15]
    literal = [r[3] for r in dice if float(r[7]) < .0033]
    require(len(marked["DICE"]) == 3 and len(exact) == 1 and not literal, "Check DICE markings")
    print("WARNING. DICE has three bold rows, one pass at 0.05/15 and none at 0.0033."
          " Keep author markings separate from recalculation.", file=sys.stderr)
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  reference_sha256=sha(ref), sources=SOURCES, source_base=BASE,
                  workbook_bold=marked, dice_exact=exact, dice_literal=literal,
                  cases={case[0]: compare(args, ref, *case) for case in cases})
    require(report["jar_sha256"] == sha(args.jar), "JAR changed during comparison")
    result = args.out / "comparison.json"
    result.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print("Compared seven analyses of 4,286 distinct table rows. See", result)


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, urllib.error.URLError) as error:
        print(f"SKIP3. {error}. Restore access to the cited sources, Java, Rscript and JAR. Retry in a new directory.", file=sys.stderr)
        sys.exit(3)
    except Exception as error:
        print(f"FAIL2. {error}. Review pinned sources, runtime and discrepancies. Discard partial results.", file=sys.stderr)
        sys.exit(2)
