#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the Java chromosome scorer, the default adapter and a direct PLINK 2 run."""
import argparse
import json
import math
from pathlib import Path

from check_glm import read_tsv, require, run, sha

N = 64
POSITIONS = [100, 105, 122, 150, 199, 200, 300, 301, 320, 401]
# The reference selection is explicit, independent of the Java exclusion code.
EXPECTED = {1: [100, 105, 122, 150, 199, 200, 300, 301, 320], 6: [100, 105, 122, 150, 199, 301, 320]}


def fixture(work):
    for field in ("DS", "GP"):
        with (work / (field + ".vcf")).open("w", encoding="ascii", newline="\n") as vcf:
            print("##fileformat=VCFv4.2", file=vcf)
            print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=vcf)
            num = "1" if field == "DS" else "G"
            print(f'##FORMAT=<ID={field},Number={num},Type=Float,Description="Synthetic">', file=vcf)
            print("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
                  *(f"s{i}" for i in range(N)), sep="\t", file=vcf)
            for chrom in EXPECTED:
                for j, pos in enumerate(POSITIONS):
                    cells = []
                    for i in range(N):
                        d = ((17*i + 5*j + chrom) % 33) / 16
                        if pos == 320 or i == 0 or (i+2*j) % 13 == 0:
                            value = "./.:."
                        elif (i+j) % 11 == 0:
                            value = "0/1:."
                        elif field == "DS":
                            value = f"./.:{d}"
                        else:
                            value = f"./.:{1-d/2},0,{d/2}"
                        cells.append(value)
                    print(chrom, pos, f"v{chrom}_{pos}", "A", "T" if pos == 401 else "G",
                          ".", "PASS", ".", "GT:"+field, *cells, sep="\t", file=vcf)
    for chrom, selected in EXPECTED.items():
        weights = [f"{chrom} absent{chrom} 510 T C 1"]
        direct = []
        for j, pos in reversed(list(enumerate(POSITIONS))):
            pair = "T A" if pos == 401 else ("G A" if j % 2 else "A G")
            weight = f"{chrom} v{chrom}_{pos} {pos} {pair} {(-1)**j * (j+2) / 32}"
            weights.append(weight)
            if pos in selected:
                direct.append(weight)
        (work / f"w{chrom}").write_text("\n".join(weights)+"\n", encoding="ascii")
        (work / f"selected{chrom}").write_text("\n".join(direct)+"\n", encoding="ascii")


def compare(work, java_dir, direct, chrom, policy):
    selected = {f"v{chrom}_{p}" for p in EXPECTED[chrom]}
    for f in (java_dir / "result.sscore.vars", work / (direct+".sscore.vars")):
        ids = f.read_text().splitlines()
        require(len(ids) == len(selected) and set(ids) == selected, "Wrong variant set")
    rows = read_tsv(java_dir / "result.sscore")
    reference = read_tsv(work / (direct+".sscore"))
    require(len(rows) == len(reference) == N, "Wrong sample count")
    errors = dict(dosage=0., average=0., total=0.)
    for i, (actual, expected) in enumerate(zip(rows, reference)):
        for key in ("#FID", "IID", "ALLELE_CT", "DENOM"):
            require(actual[key] == expected[key], f"{direct} sample {i} {key} mismatch")
        require(actual["IID"] == f"s{i}", "Sample order changed")
        count = int(actual["ALLELE_CT"])
        denom = 2 * len(selected) if policy == "mean" else count
        require(int(actual["DENOM"]) == denom, "Wrong missingness policy")
        dosage = "NAMED_ALLELE_DOSAGE_SUM"
        delta = abs(float(actual[dosage]) - float(expected[dosage]))
        require(delta <= 0.00050000001, f"{direct} observed dosage at {i} differs by {delta}")
        errors["dosage"] = max(errors["dosage"], delta)
        for name, field in (("average", "AVG"), ("total", "SUM")):
            a, b = actual["BETA_"+field], expected["SCORE1_"+field]
            if field == "AVG" and not denom:
                require(a == "NA" and math.isnan(float(b)), "Zero denominator has a defined average")
                continue
            require(math.isclose(float(a), float(b), rel_tol=5.01e-6, abs_tol=1e-13),
                    f"{direct} sample {i} {field} differs ({a}, {b})")
            errors[name] = max(errors[name], abs(float(a)-float(b)))
    return dict(samples=N, markers=len(selected), max_absolute_error=errors,
                observed_alleles=sum(int(r["ALLELE_CT"]) for r in rows),
                zero_denominators=sum(r["DENOM"] == "0" for r in rows))


def verify(work, command, home, plink):
    fixture(work)
    base = [plink, "--threads", "1", "--memory", "768"]
    run([*base, "--vcf", "DS.vcf", "dosage=DS", "--export", "bgen-1.2", "bits=16",
         "id-paste=iid", "--out", "export"], work)
    cases = {}
    for fmt in ("DS", "GP", "ref-first", "ref-last"):
        if fmt in ("DS", "GP"):
            panel = ["--vcf", fmt+".vcf", "--dosage", fmt]
            direct = ["--vcf", fmt+".vcf", "dosage=DS" if fmt == "DS" else "dosage=GP-force"]
        else:
            panel = ["--bgen", "export.bgen", "--ref-mode", fmt]
            direct = ["--bgen", "export.bgen", fmt]
            if fmt == "ref-first":
                panel.extend(["--sample", "export.sample"])
                direct.extend(["--sample", "export.sample"])
        run([*base, *direct, "--make-pgen", "--autosome", "--out", fmt], work)
        for policy in ("omit", "mean"):
            label = fmt+"-"+policy
            for chrom in EXPECTED:
                key = label+"-"+str(chrom)
                out = work / key
                flags = ["--operation", "score", *panel, "--chromosome", str(chrom), "--model-id", "control",
                         "--weights", f"w{chrom}", "--ambiguous", "drop", "--mhc", "200-300",
                         "--absent", "skip", "--missing", policy]
                run([*command, *flags, "--engine", "native", "--out", out], work)
                prefix = "ref-"+key
                extra = ["no-mean-imputation"] if policy == "omit" else []
                run([*base, "--pfile", fmt, "--score", f"selected{chrom}", "2", "4", "6", *extra,
                     "list-variants", "cols=fid,nallele,denom,dosagesum,scoreavgs,scoresums", "--out", prefix], work)
                cases[key] = compare(work, out, prefix, chrom, policy)
                if fmt == "DS":
                    adapter = work / ("adapter-"+key)
                    run([*command, *flags, "--home", home, "--out", adapter], work)
                    for name in ("weights.tsv", "weight-audit.tsv"):
                        require((adapter/name).read_bytes() == (out/name).read_bytes(), "Adapter audit differs")
                    require((adapter/"result.sscore").read_text().splitlines()[1:] ==
                            (work/(prefix+".sscore")).read_text().splitlines()[1:], "Adapter score mismatch")

            plan = work / (label+".tsv")
            plan.write_text(f"CHR\tDIRECTORY\n6\t{label}-6\n1\t{label}-1\n")
            combined = work / ("combined-"+label)
            run([*command, "--operation", "score-combine", "--parts", plan, "--scope", "subset",
                 "--standardize", "sample", "--out", combined], work)
            table = read_tsv(combined / "scores.tsv")
            parts = [read_tsv(work / f"{label}-{c}" / "scores.tsv") for c in EXPECTED]
            require(len(table) == N, "Combined sample count differs")
            for i, row in enumerate(table):
                require(all(p[i]["IID"] == row["IID"] for p in parts), "Combined sample mismatch")
                for metric in ("DENOM", "ALLELE_CT", "BETA_SUM"):
                    require(float(row[metric]) == math.fsum(float(p[i][metric]) for p in parts),
                            "Incorrect combined " + metric)
            z = [float(r["Z"]) for r in table if int(r["DENOM"])]
            require(len(z) == N - (policy == "omit") and abs(math.fsum(z)) < 1e-10 and
                    abs(math.fsum(v*v for v in z) - len(z) + 1) < 1e-10, "Incorrect sample standardization")
    return dict(cases=cases, chromosome_rows=N*len(cases), combined_rows=N*len(cases)//2,
                adapter_rows=N*4, fixture="synthetic", dosage_absolute_tolerance=0.00050000001,
                score_relative_tolerance=5.01e-6, score_absolute_tolerance=1e-13)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "home", "work", "out"):
        parser.add_argument("--"+name, required=True, type=Path)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path")
    java, jar, home = [p.resolve(strict=True) for p in (args.java, args.jar, args.home)]
    plink = home / "plink2/plink2.exe"
    lock = json.loads((Path(__file__).resolve().parents[1] / "plink-runtime-lock.json").read_text())
    expected = lock["archives"]["plink2"]["members"]["plink2.exe"]
    require(sha(plink) == expected, "Use the pinned PLINK 2 executable from install_plink.py")
    baseline = sha(jar)
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--no-config", "--no-log"]
    work = args.work.resolve()
    work.mkdir()
    report = verify(work, command, home, plink)
    require(sha(plink) == expected and sha(jar) == baseline, "Executable changed during validation")
    report.update(jar_sha256=baseline, plink_sha256=expected, checker_sha256=sha(Path(__file__)))
    with args.out.open("x", encoding="utf8") as out:
        json.dump(report, out, indent=2, sort_keys=True)
        out.write("\n")


if __name__ == "__main__":
    main()
