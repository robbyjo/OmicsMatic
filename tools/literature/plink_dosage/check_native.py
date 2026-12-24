#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native dosage GLM with independently selected PLINK 2 controls."""
import argparse
import json
import math
import random
from pathlib import Path
import sys
import tempfile

import check_glm as panel

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "plink_strata"))
import verify_contrast_dosage as overlapping

from check_glm import read_tsv, require, run, sha

MODELS = ("linear", "logistic", "firth", "firth-fallback")
# PLINK prints six significant figures. Binary effects are parsed from rounded odds ratios.
TOLERANCES = dict(BETA=6e-6, SE=6e-6, P=6e-6, A1_FREQ=6e-7)


def probabilities(source, dest):
    with dest.open("x", encoding="ascii", newline="\n") as output:
        for line in source.read_text().splitlines():
            if line.startswith("#CHROM"):
                print('##FORMAT=<ID=GP,Number=G,Type=Float,Description="Posterior">', file=output)
            if line.startswith("#"):
                print(line, file=output)
                continue
            fields = line.split("\t")
            fields[8] = "GT:DS:GP"
            for i, cell in enumerate(fields[9:]):
                gt, ds = cell.split(":")
                if ds == ".":
                    gp = "."
                else:
                    d = float(ds)
                    gp = f"{max(0,1-d)},{1-abs(1-d)},{max(0,d-1)}"
                if fields[2] == "partial":
                    if i == 4:
                        gp = "0,0,0"  # Suppresses even a called GT.
                    if i == 5:
                        gp = "."  # GT fallback.
                    if i == 6:
                        gp = ".3,.4,.29"  # Rounded triplet normalized by the reader.
                # Force GP to win over a conflicting DS.
                fields[9+i] = f"{gt}:0:{gp}"
            print("\t".join(fields), file=output)


def compare(source, native, model, expected):
    raw = read_tsv(source)
    require([r["ID"] for r in raw] == [r["ID"] for r in native] == list(expected),
            f"Selection or row order changed in {source.name}")
    differences = dict.fromkeys(TOLERANCES, 0.)
    excluded, provisional, firth = {}, [], []
    for a, b in zip(raw, native):
        key = a["ID"]
        require(a["TEST"] == "ADD" and a["ALT"] == a["A1"], key)
        for k in ("REF", "ALT", "A1", "OBS_CT"):
            require(a[k] == b[k], f"{key} {k} {a[k]} != {b[k]}")
        status = a["ERRCODE"]
        if status not in (".", "UNFINISHED"):
            require(b["STATUS"] != "PASS" and all(b[k] == "NA" for k in ("BETA", "SE", "P")),
                    f"Unmasked failure {key} {status}")
            require((status.startswith("SEPARATION") and b["STATUS"] == "SEPARATION") or
                    (status.startswith("CONST") and b["STATUS"] == "CONST_ALLELE"),
                    f"Different failure {key} {status} {b['STATUS']}")
            excluded[key] = status
            continue
        require(b["STATUS"] == "PASS", f"{key} unexpected {b['STATUS']}")
        require(b["FIRTH"] == a.get("FIRTH?", "Y" if model == "firth" else "N"), key)
        if status == "UNFINISHED":
            # The independent Java iteration may converge where PLINK reaches its iteration cap.
            require(key == "separated" and b["FIRTH"] == "Y", f"Unexpected provisional fit {key}")
            provisional.append(key)
            continue
        if b["FIRTH"] == "Y":
            firth.append(key)
        ref = dict(BETA=float(a["BETA"]) if model == "linear" else math.log(float(a["OR"])),
                   SE=float(a["SE"] if model == "linear" else a["LOG(OR)_SE"]),
                   P=float(a["P"]), A1_FREQ=float(a["A1_FREQ"]))
        for field, value in ref.items():
            error = abs(float(b[field]) - value)
            require(error <= TOLERANCES[field] * max(1., abs(value)),
                    f"{model} {key} {field} {value} != {b[field]} ({error})")
            if field == "P" and value < .01:
                require(math.isclose(float(b[field]), value, rel_tol=1e-5), f"{key} tail")
            differences[field] = max(differences[field], error)
    return dict(rows=len(raw), estimates_compared=len(raw)-len(excluded)-len(provisional),
                excluded=excluded, plink_unfinished_java_converged=provisional,
                firth_compared=firth, max_abs_error=differences, source_sha256=sha(source))


def add_pcs(folder):
    # Add the same deterministic PCs to the separately ordered inputs by IID.
    rng = random.Random(136)
    names = [f"pc{i}" for i in range(1, 11)]
    scores = {panel.iid(i): [f"{rng.uniform(-1, 1):.8f}" for _ in names] for i in range(panel.N)}
    for path in (folder/"cohort.tsv", folder/"external.covar"):
        lines = path.read_text().splitlines()
        with path.open("w", encoding="ascii", newline="\n") as f:
            print(lines[0], *names, sep="\t", file=f)
            for row in lines[1:]:
                print(row, *scores[row.split("\t")[1]], sep="\t", file=f)
    return "," + ",".join(names)


def regress(folder, plink, command, fmt, model, p107, pcs=False):
    folder.mkdir()
    binary = model != "linear"
    panel.tables(folder, binary)
    extra = add_pcs(folder) if pcs else ''
    if fmt in ("DS", "GP"):
        opts = ["--vcf", folder.parent / (fmt + ".vcf"), "--dosage", fmt]
    else:
        opts = ["--bgen", folder.parent / "export.bgen", "--ref-mode", fmt]
        if fmt == "ref-first":
            opts.extend(["--sample", folder.parent / "export.sample"])
    run([*command, *opts, "--cohort", "cohort.tsv", "--model", model,
         "--binary-coding", "0/1" if binary else "none", "--covariates", "age,sex" + extra,
         "--profile", "p107" if p107 else "standard", "--out", "native"], folder)
    cols = "cols=chrom,pos,ref,alt,a1freq," + ("firth," if model == "firth-fallback" else "")
    run([plink, "--pfile", folder.parent / fmt, "--threads", "1", "--memory", "768",
         "--no-psam-pheno", "--no-categorical", "--no-input-missing-phenotype",
         "--keep", "external.keep", "--pheno", "external.pheno", "--pheno-name", "TRAIT",
         "--covar", "external.covar", "--covar-name", "C1,C2" + extra,
         "--glm", "hide-covar", "omit-ref", "pheno-ids",
         *(["no-firth" if model == "logistic" else model] if binary else []),
         cols + "test,nobs,orbeta,se,tz,p,err",
         *(["--exclude-if-info", "R2 < 0.3", "--mac", "1"] if p107 else []),
         "--out", "direct"], folder)
    native = folder / "native"
    suffix = "logistic.hybrid" if model == "firth-fallback" else model
    source = folder / ("direct.TRAIT.glm." + suffix)
    expected = [k for k in panel.IDS if not p107 or k not in panel.P107_EXCLUDED]
    report = compare(source, read_tsv(native / "results.tsv"), model, expected)
    ledger = read_tsv(native / "sample-ledger.tsv")
    require([r["IID"] for r in ledger] == list(map(panel.iid, range(panel.N))), "Sample order")
    require([r["status"] for r in ledger] == ["INCLUDED"]*panel.USED +
            ["MISSING_COVARIATE", "NOT_IN_COHORT"], "Eligibility")
    audit = read_tsv(native / "variant-ledger.tsv")
    require([r["ID"] for r in audit] == panel.IDS, "Incomplete marker audit")
    require(int(audit[6]["OBS_CT"]) == panel.USED - (4 if fmt == "GP" else 3), "Partial calls")
    if p107:
        require({r["ID"] for r in audit if r["STATUS"] in ("MAC_LT_1", "R2_LT_0.3")} ==
                panel.P107_EXCLUDED, "Profile filters")
        require("at_mac" in report["firth_compared"], "Missing fallback at MAC 1")
    if report["plink_unfinished_java_converged"]:
        require("UNFINISHED" in (native / "WARNINGS.md").read_text() and
                audit[0]["ZERO_CLASS_ALLELE"] == "Y", "Missing convergence warning")
    return report


def verify(work, command, plink):
    panel.make_vcf(work / "DS.vcf")
    probabilities(work / "DS.vcf", work / "GP.vcf")
    base = [plink, "--threads", "1", "--memory", "768"]
    run([*base, "--vcf", "DS.vcf", "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "export"], work)
    cases = {}
    for fmt in ("DS", "GP", "ref-first", "ref-last"):
        if fmt in ("DS", "GP"):
            args = ["--vcf", fmt + ".vcf", "dosage=DS" if fmt == "DS" else "dosage=GP-force"]
        else:
            args = ["--bgen", "export.bgen", fmt]
            if fmt == "ref-first":
                args.extend(["--sample", "export.sample"])
        run([*base, *args, "--autosome", "--make-pgen", "--out", fmt], work)
        for case in (*MODELS, *(["p107"] if fmt in ("DS", "GP") else [])):
            key = fmt + "-" + case
            cases[key] = regress(work / key, plink, command, fmt,
                                 "firth-fallback" if case == "p107" else case, case == "p107")
    for model in ("linear", "logistic"):
        key = "age-sex-ten-pcs-" + model
        cases[key] = regress(work / key, plink, command, "DS", model, False, pcs=True)
    people, _ = overlapping.fixture(work)
    run([*command, "--vcf", "panel.vcf", "--dosage", "DS", "--cohort", "cohort.tsv",
         "--model", "logistic", "--binary-coding", "0/1", "--contrasts", ",".join(overlapping.CONTRASTS),
         "--covariates", ",".join(overlapping.PCS), "--missing", "exclude", "--out", "multi"], work)
    rows = read_tsv(work / "multi/results.tsv")
    require(len(rows) == len(overlapping.MARKERS)*len(overlapping.CONTRASTS), "Contrast count")
    for j, name in enumerate(overlapping.CONTRASTS):
        overlapping.direct(work, plink, people, j)
        cases[name] = compare(work / name / overlapping.RAW, [r for r in rows if r["stratum"] == name],
                              "logistic", overlapping.MARKERS)
    return dict(cases=cases, inputs={f: sha(work / f) for f in
                ("DS.vcf", "GP.vcf", "export.bgen", "export.sample", "panel.vcf", "cohort.tsv")},
                rows=sum(x["rows"] for x in cases.values()),
                estimates_compared=sum(x["estimates_compared"] for x in cases.values()),
                masked=sum(len(x["excluded"]) for x in cases.values()),
                unfinished_excluded=sum(len(x["plink_unfinished_java_converged"]) for x in cases.values()),
                firth_compared=sum(len(x["firth_compared"]) for x in cases.values()),
                max_abs_error={k: max(x["max_abs_error"][k] for x in cases.values()) for k in TOLERANCES})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "plink", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path")
    java, jar, plink = (p.resolve(strict=True) for p in (args.java, args.jar, args.plink))
    lock = json.loads((Path(__file__).resolve().parents[1] / "plink-runtime-lock.json").read_text())
    expected = lock["archives"]["plink2"]["members"]["plink2.exe"]
    require(sha(plink) == expected, "Use the pinned PLINK 2 executable from install_plink.py")
    baseline = sha(jar)
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "glm",
               "--engine", "native", "--no-config", "--no-log"]
    with tempfile.TemporaryDirectory(prefix="native dosage ") as tmp:
        report = verify(Path(tmp), command, plink)
    require(sha(plink) == expected and sha(jar) == baseline, "Runtime changed during validation")
    report.update(jar_sha256=baseline, plink_sha256=expected, plink_version=lock["engines"]["plink2"]["version_stdout"],
                  fixture="synthetic", tolerances=TOLERANCES)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(report["rows"], "rows,", report["estimates_compared"], "compared,",
          report["masked"], "masked,", report["unfinished_excluded"], "provisional excluded")


if __name__ == "__main__":
    main()
