"""Check the quantitative vc-java path on anonymous data against original REGENIE 4.1.3."""
import argparse
from collections import Counter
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
FULL = "skat,skato,skato-acat,acatv,acato-full"


def compare(root, label):
    raw = (root/(label+"_Y1.regenie")).read_text().splitlines()
    # REGENIE also prints marginal burden rows. These have their own comparison.
    ref = [dict(zip(raw[1].split(), line.split(), strict=True)) for line in raw[2:]]
    ref = [row for row in ref if row["TEST"] != "ADD"]
    output = root/("java-"+label)
    java = table(output/"results.tsv")
    a = {(row["ID"], row["TEST"]): row for row in ref}
    b = {(row["ID"], row["TEST"]): row for row in java}
    check(len(a) == len(b) == len(ref) == len(java) > 0 and a.keys() == b.keys(),
          (label, "missing, duplicate or extra tests", sorted(a.keys() ^ b.keys())))
    errors = {"CHISQ": 0., "LOG10P": 0.}
    for key, row in b.items():
        for field in "CHROM GENPOS ALLELE0 ALLELE1 A1FREQ N BETA SE".split():
            check(row[field] == a[key][field], (label, key, field, row[field], a[key][field]))
        for field in errors:
            value, expected = float(row[field]), float(a[key][field])
            check(math.isfinite(value) and math.isfinite(expected)
                  and math.isclose(value, expected, rel_tol=5.1e-6, abs_tol=1e-10),
                  (label, key, field, value, expected))
            errors[field] = max(errors[field], abs(value-expected))

    columns, rho = table(output/"columns.tsv"), table(output/"rho.tsv")
    members = table(output/"membership.tsv")
    if label == "rare":
        check(all(row["COLUMN"] == "ULTRA_RARE" for row in columns), "Expected full collapse")
        check(any(row["ID"] == "Z.T.0.01" and row["N_OBSERVED"] == "499" for row in columns), "Missing carrier")
    if label == "unfolded":
        check(any(row["VARIANT"] == "flip" and row["FLIPPED"] == "true"
                  and row["ROLE"] == "SINGLE_SITE" for row in members), "Incorrect high-ALT collapse")
    if label == "carry":
        check(any(row["ROLE"] == "CARRIED_COLLAPSED" for row in members), "Missing singleton carry")
    if label == "signal":
        check(max(float(row["LOG10P"]) for row in java) > 59, "Strong-association control lost")
    return dict(rows=len(java), tests=dict(sorted(Counter(row["TEST"] for row in java).items())),
                columns=len(columns), rho_rows=len(rho), tails=dict(sorted(Counter(row["METHOD"] for row in rho).items())),
                max_absolute_error={k: float(f"{v:.6g}") for k, v in errors.items()})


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

    def pair(label, prefix="", cutoff="0.01", threshold=10, tests=FULL, mac=1, first=False,
             signal=False, example=False):
        panel = "example_3chr" if prefix.startswith("fixture/") else "rare"
        sets, anno, masks = [prefix+x+".txt" for x in ("sets", "annotations", "masks")]
        fit = "signal" if signal else "fit"
        run([a.regenie, "--step", "2", "--bed", panel, *common, "--pred", fit+"_pred.list",
             "--minMAC", str(mac), "--set-list", sets, "--anno-file", anno, "--mask-def", masks,
             "--aaf-bins", cutoff, "--build-mask", "max", "--vc-maxAAF", cutoff, "--vc-tests", tests,
             "--vc-MACthr", str(threshold), "--strict-check-burden", "--out", label, *(["--ref-first"] if first else [])])
        log = (root/(label+".log")).read_text(encoding="utf8")
        check("sets with variants not in genetic data or annotation files" not in log, (label, "Check LF endings"))
        opts = ["regenie-tools", "--method", "vc-java", "--genotypes", panel, "--phenotypes", common[1],
                "--phenotype-columns", "Y1", "--covariates", "covariates.txt", "--covariate-columns", "V1,V2,V3",
                "--loco", fit+"_1.loco", "--allele-order", "first" if first else "last", "--min-mac", str(mac),
                "--set-list", sets, "--annotations", anno, "--masks", masks, "--vc-max-aaf", cutoff,
                "--vc-mac-thr", str(threshold), "--vc-tests", tests]
        if label == "study":
            opts.extend(["--combine-masks", "acat"])
        cmd = [*opts, "--out", "java-"+label]
        java(cmd)
        if example:
            examples.append(cmd)
        cases[label] = compare(root, label)
        return opts

    r010 = pair("r010", "fixture/", "0.5", example=True)
    pair("control", "fixture/syn-", "0.5", tests="skato,acato-full")
    pair("acato", "fixture/", "0.5", tests="acato")
    pair("skat", "fixture/", "0.5", tests="skat")
    pair("acatv", "fixture/", "0.5", tests="acatv")
    pair("reverse-common", "fixture/", "1", tests="skato,acato-full", first=True)
    pair("rare")
    pair("individual", cutoff="1", threshold=0)
    pair("unfolded", cutoff="1")
    pair("two-tests", threshold=2, tests="skat,acatv")
    pair("reverse-rare", cutoff="1", threshold=2, first=True)
    pair("carry", cutoff="5e-05", tests="skato,acato-full")
    pair("mac", threshold=0, mac=5)
    pair("mixed", cutoff="0.005", threshold=2, example=True)

    # Four P207-style nested classes on the synthetic variants. Categories are supplied
    # here, with no inference of deleteriousness from the sequences.
    (root/"study-sets.txt").write_text("Z 1 777 s,a,d,b,m,n,sm\n", newline="\n")
    (root/"study-annotations.txt").write_text(
        "s Z lof\na Z lof\nd Z all5\nb Z some\nm Z none\nn Z some\nsm Z none\n", newline="\n")
    (root/"study-masks.txt").write_text(
        "M1 lof\nM3 lof,all5\nM4 lof,all5,some\nM2 lof,all5,some,none\n", newline="\n")
    pair("study", "study-", threshold=2, tests="skato,skato-acat,acatv", example=True)
    per_mask = table(root/"java-study"/"results.tsv")
    combined = table(root/"java-study"/"gene-acat.tsv")
    check(len(combined) == 4 and len(per_mask) == 16, "Missing study combinations")
    # Independent Cauchy calculation for each test. These particular p-values are moderate.
    for row in combined:
        values = [float(item["LOG10P"]) for item in per_mask if item["TEST"] == row["SOURCE_TEST"]]
        check(row["SET"] == "Z" and row["MASKS"] == "M1,M3,M4,M2" and len(values) == 4, row)
        mean = sum(math.tan(math.pi*(0.5-10**-x)) for x in values)/4
        logp = -math.log10(0.5-math.atan(mean)/math.pi)
        check(abs(logp-float(row["LOG10P"])) < 1e-11, ("Cauchy comparison", row))
    # The 4.1.3 RGC strategy uses Cauchy SKAT-O for its cross-mask statistic.
    # This does not compare SBAT or the overall GENE_P.
    run([a.regenie, "--step", "2", "--bed", "rare", *common, "--pred", "fit_pred.list", "--minMAC", "1",
         "--set-list", "study-sets.txt", "--anno-file", "study-annotations.txt", "--mask-def", "study-masks.txt",
         "--aaf-bins", "0.01", "--vc-maxAAF", "0.01", "--vc-MACthr", "2", "--vc-tests", "skato,acatv",
         "--build-mask", "max", "--strict-check-burden", "--rgc-gene-p", "--sbat-napprox", "10", "--out", "rgc"])
    rgc = [s.split() for s in (root/"rgc_Y1.regenie").read_text().splitlines()[2:]]
    matches = {}
    for source, target in [("ADD-ACATV", "ADD-ACATV-ACAT"), ("ADD-SKATO-ACAT", "ADD-SKATO-ACAT")]:
        original, = [row for row in rgc if row[2] == "Z" and row[7] == target]
        observed, = [row for row in combined if row["SOURCE_TEST"] == source]
        check(original[12] == "DF=4" and math.isclose(float(original[11]), float(observed["LOG10P"]),
                                                     rel_tol=5.1e-6), (target, original, observed))
        matches[source] = dict(upstream_test=target, masks=4, log10p=float(original[11]))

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
    for file in ("results.tsv", "membership.tsv", "columns.tsv", "rho.tsv", "excluded.tsv"):
        check(sha(root/"java-sealed"/file) == sha(root/"java-r010"/file), ("sealed model", file))
    with (model/"predictions/p0.loco").open("a") as stream:
        stream.write("\n")
    java([*sealed, "--out", "tampered"], 2)
    for key, value, code in [("--masks", "absent", 3), ("--vc-mac-thr", "-1", 2),
                             ("--vc-max-aaf", "0.01,0.1", 2), ("--vc-tests", "skato,skato", 2)]:
        invalid = r010.copy()
        invalid[invalid.index(key)+1] = value
        java([*invalid, "--out", "negative"+key], code)

    # Strong quantitative signal exercises Kuonen tails and log-scale ACAT.
    with (root/"signal.txt").open("w", newline="\n") as stream:
        print("FID IID Y1", file=stream)
        for i, row in enumerate((root/"phenotype.txt").read_text().splitlines()[1:]):
            fid, iid, y, _ = row.split()
            print(fid, iid, float(y)+(12 if i in (0, 1, 2, 3, 6) else 0), file=stream)
    common[1] = "signal.txt"
    run([a.regenie, "--step", "1", "--bed", "example_3chr", *common, "--cv", "5", "--lowmem",
         "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "signal"])
    pair("signal", threshold=0, signal=True)
    return dict(regenie="4.1.3", fixtures=FIXTURES, cases=cases, sealed_tables_matched=5,
                exit_checks=[2, 3, 2, 2, 2], scores=sum(x["rows"] for x in cases.values()),
                independent_gene_acat_checks=4, upstream_gene_acat=matches,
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
