"""Check the quantitative rgc-java path on anonymous data against original REGENIE 4.1.3."""
import argparse
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile

# Share the pinned PLINK panel, explicit hard-call edge cases and R010 preparation.
COMMON = runpy.run_path(str(Path(__file__).resolve().parents[1]/"regenie_burden"/"verify.py"))
FIXTURES, check, sha, table = (COMMON[k] for k in ("FIXTURES", "check", "sha", "table"))


def compare(root, label):
    raw = (root/(label+"_Y1.regenie")).read_text().splitlines()
    ref = [dict(zip(raw[1].split(), line.split(), strict=True)) for line in raw[2:]]
    output = root/("java-"+label)
    joint = table(output/"results.tsv")
    burden = table(output/"burden/results.tsv")
    variance = table(output/"variance/results.tsv")
    java = joint + burden + variance
    a = {(row["ID"], row["TEST"]): row for row in ref}
    b = {(row["ID"], row["TEST"]): row for row in java}
    check(len(a) == len(b) == len(ref) == len(java) > 0 and a.keys() == b.keys(),
          (label, "missing, duplicate or extra tests", sorted(a.keys() ^ b.keys())))
    errors = {"CHISQ": 0., "LOG10P": 0.}
    for key, row in b.items():
        fields = ["CHROM", "GENPOS", "ALLELE0", "ALLELE1", "N"]
        if "EXTRA" in row:
            fields.append("EXTRA")
        for field in fields:
            check(row[field] == a[key][field], (label, key, field, row[field], a[key][field]))
        numerical = "SBAT" in row["TEST"] or row["TEST"].startswith("GENE_P")
        for field in ("CHISQ", "LOG10P", "A1FREQ", "BETA", "SE"):
            if row[field] == "NA":
                check(a[key][field] == "NA", (label, key, field))
                continue
            value, expected = float(row[field]), float(a[key][field])
            tol = {"CHISQ": .005, "LOG10P": .001}[field] if numerical else 1e-10
            check(math.isfinite(value) and math.isfinite(expected)
                  and math.isclose(value, expected, rel_tol=5.1e-6, abs_tol=tol),
                  (label, key, field, value, expected))
            if numerical:
                errors[field] = max(errors[field], abs(value-expected))

    # Check the selected direction, the underlying OLS fit and the retained ids.
    raw = (root/(label+"_sbat.info")).read_text().splitlines()
    fits = [dict(zip(raw[0].split(), line.split(), strict=True)) for line in raw[1:]]
    original = {(x["MASK_GROUP"], x["ID"]): x for x in fits}
    kept = [x for x in table(output/"sbat.tsv") if x["STATUS"] == "RETAINED"]
    actual = {(x["GROUP"], x["ID"]): x for x in kept}
    check(len(original) == len(fits) == len(actual) == len(kept) > 0 and original.keys() == actual.keys(),
          (label, "retained columns", sorted(original.keys() ^ actual.keys())))
    for k, row in actual.items():
        check(row["SELECTED"] == original[k]["SEL"], (label, k, "direction"))
        for field in ("BETA_SBAT", "BETA_OLS"):
            check(math.isclose(float(row[field]), float(original[k][field]), rel_tol=5.1e-6, abs_tol=1e-9),
                  (label, k, field, row[field], original[k][field]))
    return dict(rows=len(java), joint=len(joint), burden=len(burden), variance=len(variance),
                retained=len(actual), gene_p=sum(x["TEST"].startswith("GENE_P") for x in joint),
                max_abs_sbat_or_gene={k: float(f"{v:.6g}") for k, v in errors.items()})


def verify(a, root):
    def run(command, code=0):
        p = subprocess.run(command, cwd=root, timeout=180, capture_output=True)
        check(p.returncode == code, (command, p.returncode, p.stdout[-650:], p.stderr[-650:]))
        if code:
            warning = (root/command[command.index("--out")+1]/"WARNINGS.md")
            marker = {2: "FAIL2", 3: "SKIP3"}[code]
            check(marker in warning.read_text(encoding="utf8") and marker.encode() in p.stderr
                  and not (warning.parent/"results.tsv").exists(), marker)
        return p.stdout.decode(errors="replace").strip()

    def java(options, code=0):
        return run([a.java, "-jar", a.jar, *options, "--no-config", "--no-log"], code)

    check(run([a.regenie, "--version"]) == "v4.1.3", "Supply original REGENIE v4.1.3")
    for name, pin in FIXTURES.items():
        shutil.copyfile(a.fixtures/name, root/name)
        check(sha(root/name) == pin, "Restore pinned simulation " + name)
    COMMON["prepare"](root, java)
    COMMON["rare"](root)
    common = ["--phenoFile", "phenotype.txt", "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3",
              "--phenoColList", "Y1", "--threads", "1", "--seed", "17", "--bsize", "100", "--par-region", "hg19", "--qt"]
    run([a.regenie, "--step", "1", "--bed", "example_3chr", *common, "--cv", "5", "--lowmem",
         "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "fit"])
    cases = {}
    examples = []

    def pair(label, prefix="", cutoff="0.01", threshold=10, bins=None, draws=10, mac=1, first=False,
             signal=False, example=False):
        panel = "example_3chr" if prefix.startswith("fixture/") else "rare"
        sets, anno, masks = [prefix+x+".txt" for x in ("sets", "annotations", "masks")]
        fit = "signal" if signal else "fit"
        run([a.regenie, "--step", "2", "--bed", panel, *common, "--pred", fit+"_pred.list",
             "--minMAC", str(mac), "--set-list", sets, "--anno-file", anno, "--mask-def", masks,
             "--aaf-bins", bins or cutoff, "--build-mask", "max", "--vc-maxAAF", cutoff,
             "--rgc-gene-p", "--sbat-napprox", str(draws), "--sbat-verbose",
             "--vc-MACthr", str(threshold), "--strict-check-burden", "--out", label, *(["--ref-first"] if first else [])])
        log = (root/(label+".log")).read_text(encoding="utf8")
        check("sets with variants not in genetic data or annotation files" not in log, (label, "Check LF endings"))
        opts = ["regenie-tools", "--method", "rgc-java", "--genotypes", panel, "--phenotypes", common[1],
                "--phenotype-columns", "Y1", "--covariates", "covariates.txt", "--covariate-columns", "V1,V2,V3",
                "--loco", fit+"_1.loco", "--allele-order", "first" if first else "last", "--min-mac", str(mac),
                "--set-list", sets, "--annotations", anno, "--masks", masks, "--vc-max-aaf", cutoff,
                "--vc-mac-thr", str(threshold), "--aaf-bins", bins or cutoff, "--sbat-draws", str(draws)]
        cmd = [*opts, "--out", "java-"+label]
        java(cmd)
        if example:
            examples.append(cmd)
        cases[label] = compare(root, label)
        return opts

    r010 = pair("r010", "fixture/", "0.5", example=True)
    pair("enumerate", "fixture/", "0.5", draws=128)
    pair("control", "fixture/syn-", "0.5")
    pair("overlap", example=True)

    # Four P207-style nested classes on the synthetic variants. Categories are supplied
    # here, with no inference of deleteriousness from the sequences.
    (root/"study-sets.txt").write_text("Z 1 777 s,a,d,b,m,n,sm\n", newline="\n")
    (root/"study-annotations.txt").write_text(
        "s Z lof\na Z lof\nd Z all5\nb Z some\nm Z none\nn Z some\nsm Z none\n", newline="\n")
    (root/"study-masks.txt").write_text(
        "M1 lof\nM3 lof,all5\nM4 lof,all5,some\nM2 lof,all5,some,none\n", newline="\n")
    pair("study", "study-", bins="0.00001,0.0001,0.001,0.01", example=True)
    pair("mixed", "study-", bins="0.001", threshold=2)
    pair("carry", "study-", "0.0001")
    pair("lower-vc", "study-", "0.0001", bins="0.01")
    pair("single", "study-", threshold=0)
    rows = table(root/"java-study/results.tsv")
    expected = {"ADD-BURDEN-ACAT": "DF=20", "ADD-BURDEN-SBAT": "DF=4", "ADD-BURDEN-SBAT_M1": "DF=2",
                "GENE_P": "DF=4;STRONGEST_MASK=M1"}
    for key, value in expected.items():
        check([x["EXTRA"] for x in rows if x["TEST"] == key] == [value], key)

    # Mirror the adapter's portable single-trait format using this same upstream fit.
    model = root/"model"
    (model/"predictions").mkdir(parents=True)
    shutil.copyfile(root/"fit_1.loco", model/"predictions/p0.loco")
    (model/"predictions.list").write_text("Y1 predictions/p0.loco\n", newline="\n")
    for name, target, columns in [("phenotype.txt", "phenotypes.tsv", ["Y1"]),
                                  ("covariates.txt", "covariates.tsv", ["V1", "V2", "V3"])]:
        data = [line.split() for line in (root/name).read_text().splitlines()]
        indices = [0, 1, *(data[0].index(key) for key in columns)]
        with (model/target).open("w", newline="\n") as stream:
            for row in data:
                stream.write("\t".join(row[i] for i in indices) + "\n")
    files = ["phenotypes.tsv", "covariates.tsv", "predictions.list", "predictions/p0.loco"]
    metadata = dict(schema_version=1, engine="REGENIE", version="4.1.3", trait="quantitative",
                    binary_coding="none", rint=False, missing="per-trait", phenotype_columns=["Y1"],
                    covariate_columns=["V1", "V2", "V3"], categorical=[], genome_build="b37",
                    fit_allele_order="last", files_sha256={path: sha(model/path) for path in files})
    (model/"regenie-model.json").write_text(json.dumps(metadata))
    sealed = [*r010[:r010.index("--phenotypes")], "--model", "model", "--genome-build", "b37",
              "--phenotype-columns", "Y1", *r010[r010.index("--allele-order"):]]
    examples.append([*sealed, "--out", "java-sealed"])
    java(examples[-1])
    tables = list((root/"java-r010").rglob("*.tsv"))
    check(len(tables) >= 13, "Missing marginal or joint outputs")
    for file in tables:
        check(sha(root/"java-sealed"/file.relative_to(root/"java-r010")) == sha(file), ("sealed model", file))
    with (model/"predictions/p0.loco").open("a") as stream:
        stream.write("\n")
    java([*sealed, "--out", "tampered"], 2)
    for key, value, code in [("--masks", "absent", 3), ("--vc-mac-thr", "-1", 2),
                             ("--vc-max-aaf", "0.01,0.1", 2), ("--sbat-draws", "0", 2)]:
        invalid = r010.copy()
        invalid[invalid.index(key)+1] = value
        java([*invalid, "--out", "negative"+key], code)

    # Refit step 1 for a strong signal and test the extreme tail in both programs.
    with (root/"signal.txt").open("w", newline="\n") as stream:
        print("FID IID Y1", file=stream)
        for i, row in enumerate((root/"phenotype.txt").read_text().splitlines()[1:]):
            fid, iid, y, _ = row.split()
            print(fid, iid, float(y)+(12 if i in (0, 1, 2, 3, 6) else 0), file=stream)
    common[1] = "signal.txt"
    run([a.regenie, "--step", "1", "--bed", "example_3chr", *common, "--cv", "5", "--lowmem",
         "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "signal"])
    pair("signal", "study-", bins="0.00001,0.0001,0.001,0.01", threshold=0, signal=True)
    signal = table(root/"java-signal/results.tsv")
    check(max(float(x["LOG10P"]) for x in signal if x["TEST"] == "GENE_P") > 200, "Strong gene control lost")


    return dict(regenie="4.1.3", fixtures=FIXTURES, cases=cases, sealed_tables_matched=len(tables),
                exit_checks=[2, 3, 2, 2, 2], scores=sum(x["rows"] for x in cases.values()),
                joint_scores=sum(x["joint"] for x in cases.values()),
                retained=sum(x["retained"] for x in cases.values()),
                gene_p=sum(x["gene_p"] for x in cases.values()),
                examples=["java -jar omicsmatic.jar "+" ".join(cmd)+" --no-config --no-log" for cmd in examples])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--regenie", type=Path, required=True)
    parser.add_argument("--cygwin-bin", type=Path)
    parser.add_argument("--fixtures", type=Path, default=Path(__file__).resolve().parents[3]/"src/test/resources/regenie")
    a = parser.parse_args()
    a.jar, a.regenie = a.jar.resolve(), a.regenie.resolve()
    if a.cygwin_bin:
        os.environ["PATH"] = str(a.cygwin_bin.resolve()) + os.pathsep + os.environ["PATH"]
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    for path in [a.jar, a.regenie, *(a.fixtures/name for name in FIXTURES)]:
        if not path.is_file():
            raise FileNotFoundError(path)
    with tempfile.TemporaryDirectory() as d:
        report = verify(a, Path(d))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore the missing file or install the required runtime where permitted.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, IndexError) as exc:
        print("FAIL2. Check inputs, tool versions and comparison details.", exc, file=sys.stderr)
        sys.exit(2)
