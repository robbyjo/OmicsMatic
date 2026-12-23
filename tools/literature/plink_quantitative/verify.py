#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify quantitative models against PLINK 1.9 and base R on simulated traits."""
import argparse
import collections
import hashlib
import io
import json
import math
from pathlib import Path
import random
import re
import runpy
import shutil
import sys
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
HELPER = HERE.parent / "plink_strata" / "verify.py"
ops = runpy.run_path(str(HELPER))
generate, execute, read, table = [ops[k] for k in ("generate", "execute", "read", "table")]
COV = ["age", "sex", *ops["PCS"]]
SOURCE = ROOT / "src/test/resources/regenie"


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def study(work, location):
    # Read only the two public summary sheets from the verified release.
    pin = json.loads((ROOT / "docs/literature/biostrings/P097-REFERENCES.json").read_text(encoding="utf8"))
    pin = pin["public_reference_files"]["41588_2025_2413_MOESM10_ESM.xlsx"]
    if location == "public":
        with urllib.request.urlopen(pin["source"], timeout=90) as response:
            raw = response.read(pin["bytes"] + 1)
    else:
        raw = Path(location).read_bytes()
    assert digest(raw) == pin["sha256"] and len(raw) == pin["bytes"]
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        sheets = [s.attrib["name"] for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        assert sheets[3:5] == ["ST3", "ST4"]
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]

        def getrows(i):
            with book.open(f"xl/worksheets/sheet{i}.xml") as sheet:
                for _, row in ET.iterparse(sheet):
                    if row.tag.endswith("}row"):
                        a = {}
                        for col in row.findall("./{*}c"):
                            value = col.findtext("{*}v")
                            if value is not None:
                                a[re.sub("[0-9]", "", col.get("r"))] = strings[int(value)] if col.get("t") == "s" else value
                        if a:
                            yield a
                        row.clear()

        st3 = list(getrows(4))[2:]
        st4 = list(getrows(5))[2:]
    assert len(st4) == 23760 and len(st3) == 438
    counts = collections.Counter(x["D"] for x in st4)
    assert set(counts) == {"age", "sex", *["genoPC" + str(i) for i in range(1, 11)]}
    assert set(counts.values()) == {1980} and len({x["A"] for x in st4}) == 1980
    assert len({(x["A"], x["D"]) for x in st4}) == len(st4)
    table(work / "st4.tsv", [["term", "stat", "n", "p"], *[[x["D"], x["G"], x["E"], x["H"]] for x in st4]])
    signals = collections.Counter(int(x["M"]) for x in st3)
    assert signals == {1: 364, 2: 52, 3: 19, 4: 3}
    assert all(0 < float(x["L"]) < (5e-8 if int(x["M"]) == 1 else 1e-6) for x in st3)
    return dict(source=pin["source"], sha256=pin["sha256"], ST3_counts=dict(sorted(signals.items())),
                ST4_rows=len(st4), ST4_proteins=1980, ST4_terms=len(counts))


def samples(work):
    people, ids = generate(SOURCE, work)
    raw = (work / "test.bed").read_bytes()

    def g(j, i):
        return (2, 0, 1, 0)[(raw[3 + 125*j + i//4] >> (2*(i%4))) & 3]

    markers = [j for j in range(100) if 270 < sum(g(j, i) for i in range(500)) < 730]
    assert len(markers) >= 4
    rng = random.Random(97034)
    for i, r in enumerate(people):
        noise = rng.gauss(0, .48)
        effect = 1.4*g(markers[0], i) - .9*g(markers[1], i) + .6*g(markers[2], i)
        r["levelA"] = "NA" if i in (11, 18, 72) else math.exp(1 + .025*r["age"] - .6*r["sex"] + effect + noise)
        r["levelB"] = "NA" if i in (14, 112) else math.exp(.5 + .1*r["pc1"] + float(r["qt"]))
        if i in (83, 299):
            r["age"] = "NA"
    for name, traits in (("multi", ["levelA", "levelB"]), ("single", ["levelA"])):
        columns = ["fid", "iid", *COV, *traits]
        table(work / (name + ".tsv"), [columns, *[[r[k] for k in columns] for r in reversed(people)]])
    fixed = [ids[markers[1]], ids[markers[0]]]
    table(work / "fixed.txt", [[s] for s in fixed])
    return people, ids, fixed


def plink(exe, work, people, trait, normalized, fixed, label, only):
    selected = [r for r in people if "NA" not in [r[trait], *[r[k] for k in COV]]]
    table(work / "keep", [[r["fid"], r["iid"]] for r in selected])
    table(work / "trait", [[r["fid"], r["iid"], normalized[r["fid"], r["iid"]] if normalized else math.log(r[trait])]
                           for r in selected])
    args = [exe, "--bfile", "test", "--pheno", "trait", "--keep", "keep", "--allow-no-sex",
            "--memory", "128", "--threads", "1", "--keep-allele-order", "--ci", "0.95", "--out", label]
    if not normalized:
        table(work / "cov", [["FID", "IID", *COV], *[
            [r["fid"], r["iid"], *[r[k] for k in COV]] for r in selected]])
        args.extend(["--covar", "cov"])
    if fixed:
        table(work / "conditions", [[key] for key in fixed])
        args.extend(["--condition-list", "conditions"])
    execute([*args, "--linear", "no-snp" if only else "hide-covar"], work)
    text = (work / (label + ".assoc.linear")).read_text().splitlines()
    return [dict(zip(text[0].split(), line.split(), strict=True)) for line in text[1:]]


def numeric(rows, original, terms, predictors):
    key, refkey = ("term", "TEST") if terms else ("id", "SNP")
    expected = {r[refkey]: r for r in original if r["P"] != "NA"}
    assert len(expected) == len(rows) and expected.keys() == {r[key] for r in rows}
    for row in rows:
        ref = expected[row[key]]
        if not terms:
            assert (row["chr"], row["pos"], row["a1"]) == (ref["CHR"], ref["BP"], ref["A1"])
        assert row["n"] == ref["NMISS"] and int(row["df"]) == int(row["n"])-predictors-1
        for col, name in (("beta", "BETA"), ("se", "SE"), ("t", "STAT"), ("p", "P")):
            x, y = float(row[col]), float(ref[name])
            assert math.isclose(x, y, rel_tol=5.1e-4, abs_tol=1e-280), (row[key], col, x, y)
    return len(rows)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--plink1", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--workbook", help="P097 local workbook path or public for in-memory retrieval")
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    java, rscript = shutil.which(args.java), shutil.which(args.rscript)
    if not java or not rscript or not args.plink1.is_file() or not args.jar.is_file():
        print("SKIP3. Supply accessible Java, Rscript, PLINK 1.9 and JAR paths. "
              "Only verification requires R and PLINK.", file=sys.stderr)
        return 3
    if args.work is None:
        parser.error("Use --work with a new directory")
    work = args.work.resolve()
    work.mkdir()
    people, ids, fixed = samples(work)
    study_results = study(work, args.workbook) if args.workbook else None
    execute([rscript, "--vanilla", HERE / "reference.R"], work)
    if study_results:
        intervals = read(work / "intervals.tsv")
        assert len(intervals) == 23760 and all(r["agree"] == "1" for r in intervals)
        study_results["ST4_intervals_agree"] = len(intervals)

    exe = args.plink1.resolve()
    prefix = [java, "-jar", args.jar.resolve()]
    initial = ["plink-tools", "--task", "quantitative", "--engine", "native", "--missing", "exclude",
               "--covariates", ",".join(COV)]
    bed = ["--bfile", "test", "--genome-build", "GRCh37"]
    condition = ["--condition-list", "fixed.txt"]
    rank = ["--transform", "log-residual-int", "--rank-method"]
    threshold = ["--initial-p", "5e-8", "--conditional-p", "1e-6", "--max-steps", "6"]
    examples = []

    def run(label, model, table_name, extra):
        command = [*initial, "--model", model, "--cohort", table_name + ".tsv", *extra, "--out", label]
        examples.append("java -jar omicsmatic.jar " + " ".join(command))
        r = execute([*prefix, *command], work)
        assert "WARNING" in r.stderr and (work / label / "WARNINGS.md").exists()
        return command

    run("joint", "no-snp", "multi", ["--transform", "log"])
    run("ranked", "prepare", "multi", [*rank, "midpoint"])
    run("fixed", "no-snp", "single", ["--transform", "log", *bed, *condition])
    run("scan", "scan", "single", ["--transform", "log", *bed, *condition])
    step = run("forward", "stepwise", "single", [*rank, "blom", *bed, *threshold])

    assert (work / "joint/covariates.tsv").read_bytes() == (work / "ranked/covariates.tsv").read_bytes()
    checked = 0
    for label, traits, method in (("ranked", ("levelA", "levelB"), "midpoint"), ("forward", ("levelA",), "blom")):
        y = read(work / (method + ".tsv"))
        expected = {(r["fid"], r["iid"]): r for r in y}
        rows = read(work / label / "transformed.tsv")
        assert len(expected) == len(rows) == len(people)
        for r in rows:
            other = expected.pop((r["fid"], r["iid"]))
            for name in traits:
                if other[name] == "NA":
                    assert r[name] == "NA"
                else:
                    assert abs(float(other[name])-float(r[name])) <= 1e-11
                    checked += 1
    nterms = 0
    for label, traits, terms in (("joint", ["levelA", "levelB"], []), ("fixed", ["levelA"], fixed)):
        effects = read(work / label / "covariates.tsv")
        for trait in traits:
            original = plink(exe, work, people, trait, None, terms, label + trait, True)
            nterms += numeric([x for x in effects if x["trait"] == trait], original, True, len(COV)+len(terms))

    panels = []
    for label in ("scan", "forward"):
        normalized = None if label == "scan" else {(r["fid"], r["iid"]): r["levelA"] for r in read(work / "blom.tsv")}
        selected = fixed.copy() if label == "scan" else []
        effects = read(work / label / "results.tsv")
        exclusions = read(work / label / "issues.tsv")
        for r in read(work / label / "rounds.tsv"):
            index = r["round"]
            original = plink(exe, work, people, "levelA", normalized, selected, label + index, False)
            assert [x["SNP"] for x in original] == ids
            rows = [x for x in effects if x["round"] == index]
            withheld = {x["variant"] for x in exclusions if x["round"] == index}
            assert {x["SNP"] for x in original if x["P"] == "NA"} == set(selected) | withheld
            count = numeric(rows, original, False, (0 if normalized else len(COV))+len(selected)+1)
            assert count == int(r["tested"]) and len(withheld) == int(r["withheld"])
            lead = min((x for x in original if x["P"] != "NA"), key=lambda x: float(x["P"]))
            decision = "SCAN" if label == "scan" else (
                "ADD" if float(lead["P"]) < (1e-6 if selected else 5e-8) else "STOP_THRESHOLD")
            assert lead["SNP"] == r["best"] and r["decision"] == decision
            panels.append(dict(label=label, round=int(index), conditions=selected.copy(), eligible=int(r["eligible"]),
                               tested=count, withheld=sorted(withheld), lead=lead["SNP"], action=decision))
            if decision == "ADD":
                selected.append(lead["SNP"])
        assert sum(r["tested"] for r in panels if r["label"] == label) == len(effects)
    assert len(selected) >= 2 and panels[-1]["action"] == "STOP_THRESHOLD"

    exits = []
    for key, value, code in (("cohort", "absent.tsv", 3), ("initial-p", "0", 2),
                             ("rank-method", "invalid", 2), ("max-steps", "0", 2)):
        cmd = step.copy()
        cmd[cmd.index("--" + key) + 1] = value
        cmd[-1] = "bad-" + key
        failed = execute([*prefix, *cmd], work, code)
        assert ("SKIP3" if code == 3 else "FAIL2") in failed.stderr
        assert (work / cmd[-1] / "WARNINGS.md").exists() and not (work / cmd[-1] / "results.tsv").exists()
        exits.append(failed.returncode)
    print(json.dumps(dict(study=study_results, samples=len(people), variants=len(ids), fixtures=ops["FIXTURES"],
                          ranked=checked, terms=nterms, tests=sum(x["tested"] for x in panels), cases=panels,
                          exit_checks=exits, examples=examples), indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
