"""Compare binary gene burden tests on anonymous simulations with REGENIE 4.1.3 and base R."""
import argparse
from collections import Counter, defaultdict
import json
import math
import os
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile

COMMON = runpy.run_path(str(Path(__file__).resolve().parents[1]/"regenie_burden"/"verify.py"))
check, sha, table = (COMMON[k] for k in ("check", "sha", "table"))
FIXTURES = dict(COMMON["FIXTURES"])
FIXTURES["phenotype_bin.txt"] = "1f5878159e0d83290c01ed6d1da7f32dd244585111f1794e75d36ec41cdc3415"
NUMERIC = "A1FREQ A1FREQ_CASES A1FREQ_CONTROLS BETA SE CHISQ LOG10P".split()
# Stress controls correct even weak scores at P < .99. Very rare genotypes
# can give different coefficient stopping points in the external optimizer.
STRESS = {"full", "fast", "back", "all"}


def cardiac(root):
    # Two thousand fictitious participants. Alternate count four is exactly
    # MAF 0.001. Exclude it explicitly in the upstream comparison input.
    n = 2000
    keys = [f"{i+1} {i+1}" for i in range(n)]

    def write(name, content):
        (root/name).write_text("\n".join(content)+"\n", newline="\n")

    write("cardiac.fam", [k+" 0 0 1 -9" for k in keys])
    write("cardiac.txt", ["FID IID Y1"]+[f"{k} {int(i % 5 == 0)}" for i, k in enumerate(keys)])
    write("unadjusted.loco", ["FID_IID "+" ".join(k.replace(" ", "_") for k in keys), "1"+" 0"*n])
    bim, anno, sets, filtered = [], [], [], []
    bed = bytearray((0x6c, 0x1b, 1))
    for i, (count, cases) in enumerate([(20, 16), (24, 1), (19, 5), (3, 1), (2, 1)]):
        name = f"G{i}"
        pos = 100*(i+1)
        controls = [j for j in range(pos, pos+80) if j % 5]
        ids = []
        for category in ("ptv", "missense"):
            ncase = cases if category == "ptv" else count//4
            carriers = [pos+j*5 for j in range(ncase)]+controls[:count-ncase]
            while carriers:
                k = min(3, len(carriers))
                subset = carriers[:k]
                carriers = carriers[k:]
                variant = f"v{len(bim)+1}"
                ids.append(variant)
                bim.append(f"1 {variant} 0 {len(bim)+1} C A")
                anno.append(f"{variant} {name} {category}")
                packed = bytearray([255])*(n//4)
                for sample in subset:
                    packed[sample//4] &= ~(1 << (2*(sample % 4)))
                bed.extend(packed)
        filtered.append(f"{name} 1 {pos} "+",".join(ids))
        edge = f"boundary{i}"
        bim.append(f"1 {edge} 0 {len(bim)+1} C A")
        anno.append(f"{edge} {name} ptv")
        packed = bytearray([255])*(n//4)
        packed[-1] = 0xaa
        bed.extend(packed)
        sets.append(filtered[-1]+","+edge)
    (root/"cardiac.bed").write_bytes(bed)
    write("cardiac.bim", bim)
    write("cardiac-sets.txt", sets)
    write("cardiac-filtered.txt", filtered)
    write("cardiac-annotations.txt", anno)
    write("cardiac-reference.txt", [x for x in anno if not x.startswith("boundary")])
    write("cardiac-masks.txt", ["PTV ptv", "MIS missense"])


def check_bh(dest, scores):
    families = defaultdict(list)
    for row in scores.values():
        families[row["ALLELE1"]].append(row)
    reported = table(dest/"bh.tsv")
    by_id = {row["ID"]: row for row in reported}
    check(len(by_id) == len(reported) and by_id.keys() == scores.keys(), "Missing BH results")
    for family, rows in families.items():
        # Check against probabilities, independently of Java's log-scale recurrence.
        ranked = sorted(rows, key=lambda x: -float(x["LOG10P"]))
        n = len(rows)
        for i, entry in enumerate(ranked):
            check(entry["ID"] in by_id, entry)
            row = by_id[entry["ID"]]
            expected = min([1.]+[n*10**-float(ranked[k]["LOG10P"])/(k+1) for k in range(i, n)])
            check(row["ALLELE1"] == family and row["ATTEMPTED"] == str(n) and row["FAILED"] == "0"
                  and row["STATUS"] == "OK" and row["LOG10P"] == entry["LOG10P"]
                  and abs(float(row["BH_LOG10P"])+math.log10(expected)) < 1e-10, row)
    return len(families)


def compare(root, label, threshold, correction):
    raw = (root/(label+"_Y1.regenie")).read_text().splitlines()
    ref = [dict(zip(raw[1].split(), line.split(), strict=True)) for line in raw[2:]]
    dest = root/("java-"+label)
    java = table(dest/"results.tsv")
    a = {row["ID"]: row for row in ref}
    b = {row["ID"]: row for row in java}
    check(len(a) == len(b) == len(ref) == len(java) > 0 and a.keys() == b.keys(),
          (label, "missing, duplicate or extra rows", sorted(a.keys() ^ b.keys())))
    if label in STRESS:
        scores = {x["ID"]: x["LOG10P"] for x in table(root/"java-score/results.tsv")}
    errors = dict.fromkeys(NUMERIC, 0.)
    for key, row in b.items():
        for field in "CHROM GENPOS ALLELE0 ALLELE1 N N_CASES N_CONTROLS TEST".split():
            check(row[field] == a[key][field], (label, key, field, row[field], a[key][field]))
        check(int(row["N_CASES"])+int(row["N_CONTROLS"]) == int(row["N"]), row)
        initial = float(row["SCORE_LOG10P"])
        corrected = correction != "none" and initial > -math.log10(float(threshold))
        method = correction.upper().replace("-", "_") if corrected else "SCORE"
        check(method == row["CORRECTION"], (label, key, method, row["CORRECTION"]))
        if label in STRESS:
            check(row["SCORE_LOG10P"] == scores[key], (label, key, "score changed"))
        if not corrected:
            check(row["LOG10P"] == row["SCORE_LOG10P"], (label, key, "score"))
        for field in NUMERIC:
            value, expected = float(row[field]), float(a[key][field])
            limits = dict(BETA=2e-4, SE=3e-4, CHISQ=2e-5, LOG10P=1e-5)
            if label in STRESS:
                limits.update(BETA=.003, SE=.03 if label == "back" else .001)
            tol = limits.get(field, 1e-12) if corrected else 1e-12
            check(math.isfinite(value) and math.isfinite(expected)
                  and math.isclose(value, expected, rel_tol=5.1e-6, abs_tol=tol),
                  (label, key, field, value, expected))
            errors[field] = max(errors[field], abs(value-expected))

    literal = defaultdict(list)
    carried = set()
    for row in table(dest/"membership.tsv"):
        if row["ORIGIN"] == "carried_singleton":
            carried.add(row["ID"])
        else:
            literal[row["ID"]].append(row["VARIANT"])
    printed = {}
    for line in (root/(label+"_masks.snplist")).read_text().splitlines():
        key, chrom, pos, ids = line.split()
        check(key not in printed and ids.split(",") == literal[key], (label, key, ids, literal[key]))
        printed[key] = (chrom, pos)
    for k, row in b.items():
        if literal[k]:
            check(printed.get(k) == (row["CHROM"], row["GENPOS"]), (label, k, "missing SNP list"))
        else:
            check(k not in printed and k in carried, (label, k, "unexpected empty bin"))
    if label in ("ukb", "gel", "approx"):
        check(len(java) == (4 if label == "ukb" else 8), (label, "incorrect MAC threshold"))
        excluded = [r for r in table(dest/"sites.tsv") if r["STATUS"] == "SITE_MAF"]
        check(len(excluded) == 5 and all(float(r["AAF"]) == .001 for r in excluded), "Frequency boundary")
        check(b["G0.PTV.0.001"]["CORRECTION"] != "SCORE" and b["G0.MIS.0.001"]["CORRECTION"] == "SCORE",
              "Correction threshold")
    return dict(rows=len(java), methods=dict(Counter(r["CORRECTION"] for r in java)),
                families=check_bh(dest, b), literal_snp_lists=len(printed), carried_masks=len(carried),
                max_absolute_error={k: float(f"{v:.7g}") for k, v in errors.items()})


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
    common = ["--phenoFile", "phenotype_bin.txt", "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3",
              "--phenoColList", "Y1", "--threads", "1", "--seed", "17", "--bsize", "100", "--par-region", "hg19", "--bt", "--minCaseCount", "1"]
    run([a.regenie, "--step", "1", "--bed", "example_3chr", *common, "--cv", "5", "--lowmem",
         "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "fit"])
    cases = {}
    examples = []

    cardiac(root)

    def pair(label, prefix="", bins=".002,.005,.5,1", rule="max", test="additive", mac=1,
             correction="none", threshold=".01", carriers=False, back=False, example=False, first=False):
        synthetic = prefix == "cardiac-"
        panel = "cardiac" if synthetic else "example_3chr" if prefix.startswith("fixture/") else "rare"
        sets, anno, masks = [prefix+x+".txt" for x in ("sets", "annotations", "masks")]
        reference = ["--ignore-pred", "--bt", "--threads", "1", "--bsize", "100", "--seed", "17",
                     "--phenoFile", "cardiac.txt", "--phenoColList", "Y1"] if synthetic else [
                         *common, "--pred", "fit_pred.list"]
        original = [a.regenie, "--step", "2", "--bed", panel, *reference, "--minMAC", str(mac),
                    "--set-list", "cardiac-filtered.txt" if synthetic else sets,
                    "--anno-file", "cardiac-reference.txt" if synthetic else anno, "--mask-def", masks,
                    "--aaf-bins", bins, "--build-mask", rule, "--test", test, "--write-mask-snplist",
                    "--strict-check-burden", "--af-cc", "--out", label]
        opts = ["regenie-tools", "--method", "bt-burden-java", "--genotypes", panel, "--phenotypes",
                "cardiac.txt" if synthetic else "phenotype_bin.txt", "--phenotype-columns", "Y1"]
        if not synthetic:
            opts += ["--covariates", "covariates.txt", "--covariate-columns", "V1,V2,V3"]
        opts += ["--loco", "unadjusted.loco" if synthetic else "fit_1.loco", "--allele-order",
                 "first" if first else "last", "--min-mac", str(mac), "--set-list", sets,
                 "--annotations", anno, "--masks", masks, "--mask-rule", rule, "--aaf-bins", bins,
                 "--test", test, "--adjust", "bh"]
        if label in ("recessive-min", "recessive-firth"):
            original += ["--minHOMs", "2"]
            opts += ["--min-homs", "2"]
        if first:
            original.append("--ref-first")
        if synthetic:
            opts += ["--site-maf-lt", ".001"]
        if correction != "none":
            original += ["--firth", "--pThresh", threshold]
            opts += ["--correction", correction, "--p-threshold", threshold]
            if correction == "firth-approx":
                original += ["--approx"]+([] if carriers else ["--skip-fast-firth"])
                opts += ["--approx-carriers", str(carriers).lower()]
            if back:
                original.append("--firth-se")
                opts += ["--firth-se", "true"]
        run(original)
        log = (root/(label+".log")).read_text(encoding="utf8")
        check("sets with variants not in genetic data or annotation files" not in log, (label, "Check LF endings"))
        cmd = [*opts, "--out", "java-"+label]
        java(cmd)
        if example:
            examples.append(cmd)
        cases[label] = compare(root, label, threshold, correction)
        return opts

    r010 = pair("r010", "fixture/", ".5")
    pair("control", "fixture/syn-", ".5")
    pair("score")
    pair("mac", mac=5)
    pair("reverse", first=True)
    pair("sum", rule="sum")
    pair("comphet", rule="comphet")
    pair("dominant", test="dominant")
    pair("recessive", test="recessive")
    pair("recessive-min", test="recessive")
    pair("recessive-firth", "fixture/", ".5", test="recessive", correction="firth", threshold=".05", example=True)
    check(cases["recessive-min"]["rows"] < cases["recessive"]["rows"], "Minimum homozygote filter")
    check(0 < cases["recessive-firth"]["methods"].get("FIRTH", 0) < cases["recessive-firth"]["rows"],
          "Expected score and Firth recessive results")
    pair("compound-recessive", rule="comphet", test="recessive")
    pair("carry", bins=".00005,.002,.005,.5,1")
    pair("full", correction="firth", threshold=".99")
    pair("fast", correction="firth-approx", threshold=".99", carriers=True)
    pair("all", correction="firth-approx", threshold=".99")
    pair("back", correction="firth", threshold=".99", back=True)
    pair("ukb", "cardiac-", ".001", mac=20, correction="firth", example=True)
    pair("gel", "cardiac-", ".001", mac=3, correction="firth")
    pair("approx", "cardiac-", ".001", mac=3, correction="firth-approx", carriers=True, example=True)
    rcheck = Path(__file__).resolve().with_name("check.R")
    fit_errors = run([a.rscript, "--vanilla", rcheck]).split()
    check(len(fit_errors) == 6 and int(fit_errors[0]) == 8 and max(map(float, fit_errors[1:])) < 1e-7,
          ("independent R fits", fit_errors))

    # Mirror the adapter's portable single-trait format using this same upstream fit.
    model = root/"model"
    (model/"predictions").mkdir(parents=True)
    shutil.copyfile(root/"fit_1.loco", model/"predictions/p0.loco")
    (model/"predictions.list").write_text("Y1 predictions/p0.loco\n", newline="\n")
    for name, target, columns in [("phenotype_bin.txt", "phenotypes.tsv", ["Y1"]),
                                  ("covariates.txt", "covariates.tsv", ["V1", "V2", "V3"])]:
        data = [line.split() for line in (root/name).read_text().splitlines()]
        indices = [0, 1, *(data[0].index(key) for key in columns)]
        with (model/target).open("w", newline="\n") as stream:
            for row in data:
                stream.write("\t".join(row[i] for i in indices) + "\n")
    files = ["phenotypes.tsv", "covariates.tsv", "predictions.list", "predictions/p0.loco"]
    metadata = dict(schema_version=1, engine="REGENIE", version="4.1.3", trait="binary",
                    binary_coding="0/1", rint=False, missing="per-trait", phenotype_columns=["Y1"],
                    covariate_columns=["V1", "V2", "V3"], categorical=[], genome_build="b37",
                    fit_allele_order="last", files_sha256={path: sha(model/path) for path in files})
    (model/"regenie-model.json").write_text(json.dumps(metadata))
    sealed = [*r010[:r010.index("--phenotypes")], "--model", "model", "--genome-build", "b37",
              "--phenotype-columns", "Y1", *r010[r010.index("--allele-order"):]]
    examples.append([*sealed, "--out", "java-sealed"])
    java(examples[-1])
    tables = list((root/"java-r010").rglob("*.tsv"))
    check(len(tables) == 5, "Missing burden outputs")
    for file in tables:
        check(sha(root/"java-sealed"/file.relative_to(root/"java-r010")) == sha(file), ("sealed model", file))
    with (model/"predictions/p0.loco").open("a") as stream:
        stream.write("\n")
    java([*sealed, "--out", "tampered"], 2)
    for key, value, code in [("--masks", "absent", 3), ("--min-mac", "-1", 2),
                             ("--mask-rule", "unknown", 2), ("--adjust", "invalid", 2)]:
        invalid = r010.copy()
        invalid[invalid.index(key)+1] = value
        java([*invalid, "--out", "negative"+key], code)

    return dict(regenie="4.1.3", fixtures=FIXTURES, cases=cases, sealed_tables_matched=len(tables),
                exit_checks=[2, 3, 2, 2, 2], scores=sum(x["rows"] for x in cases.values()),
                families=sum(x["families"] for x in cases.values()),
                corrected=sum(x["rows"]-x["methods"].get("SCORE", 0) for x in cases.values()),
                independent_firth_fits=int(fit_errors[0]), r_max_absolute_error=dict(zip(
                    ["BETA", "SE", "CHISQ", "LOG10P", "SCORE_LOG10P"], map(float, fit_errors[1:]), strict=True)),
                examples=["java -jar omicsmatic.jar "+" ".join(cmd)+" --no-config --no-log" for cmd in examples])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--regenie", type=Path, required=True)
    parser.add_argument("--cygwin-bin", type=Path)
    parser.add_argument("--fixtures", type=Path, default=Path(__file__).resolve().parents[3]/"src/test/resources/regenie")
    a = parser.parse_args()
    a.jar, a.regenie = a.jar.resolve(), a.regenie.resolve()
    if a.cygwin_bin:
        os.environ["PATH"] = str(a.cygwin_bin.resolve()) + os.pathsep + os.environ["PATH"]
    os.environ.update(LC_ALL="C", LANG="C", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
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
