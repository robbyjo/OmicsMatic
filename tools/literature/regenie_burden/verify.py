"""Compare quantitative gene masks against REGENIE 4.1.3 using anonymous simulations."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

FIXTURES = {
    "example_3chr.bed": "04e77d32c4c499b2dd5cf8f7845553cb122df13abc874581fdbc037301a090b9",
    "example_3chr.bim": "c583f94b51855dde94c9b99a1a44673c564f3dbe5f7f51940a5e80c890138fe2",
    "example_3chr.fam": "ecce9445d618baf1469c83fcc828cad6212891ddf897f98d354c625696532a33",
    "phenotype.txt": "11cefda9d6dcaf5e4501a484e9943666b06f8d659853537ba1b55a6bc5e28028",
    "covariates.txt": "0d588a0cb4e335f50ace51734128232d5c24e49416182dee446bfaceea2d9749",
}
FIELDS = "A1FREQ BETA SE CHISQ LOG10P".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def rare(root):
    """Generate known singleton, threshold, allele-order and missingness cases."""
    # Use LF throughout. CRLF can make Cygwin REGENIE drop the last ID in each set.
    calls = {
        "s": ("sin", [1]), "a": ("double", [0, 2]), "d": ("five", [1, 2, 1, 1]),
        "b": ("six", [0]*4 + [2]*3), "m": ("mis", [1, -1, -1, 1, -1, 2, -1]),
        "sm": ("sinm", [1, -1, -1, -1]), "n": ("mis", [-1, 0, -1, 0, 1, -1, 1]),
        "flip": ("hf", [1]+[2]*499), "h": ("hi", [2]*251), "tie": ("equal", [2]*250),
        "r": ("other", []), "q": ("other", [2]*500), "none": ("other", [-1]*500),
    }
    shutil.copyfile(root/"example_3chr.fam", root/"rare.fam")
    packed = bytearray([108, 27, 1])
    with (root/"rare.bim").open("w", newline="\n") as bim:
        for i, (name, (_, values)) in enumerate(calls.items(), 1):
            bim.write(f"1\t{name}\t0\t{i}\tA\tT\n")
            bits = [{0: 3, 1: 2, 2: 0, -1: 1}[g] for g in values+[0]*(500-len(values))]
            for j in range(0, 500, 4):
                packed.append(sum(v << (2*k) for k, v in enumerate(bits[j:j+4])))
    (root/"rare.bed").write_bytes(packed)
    (root/"sets.txt").write_text("Z 1 777 " + ",".join(reversed(calls)) + "\nA 1 200 s,a\n", newline="\n")
    (root/"annotations.txt").write_text("".join(f"{name} Z {calls[name][0]}\n" for name in reversed(calls))
                                       + "s A sin\na A double\n", newline="\n")
    (root/"masks.txt").write_text("ZZ sin,double,five,six\nA sin\nB double\nT mis\nY sinm\nC hf\nD hi\n"
                                  "E equal\nF other\nG mis,sinm,sin\n", newline="\n")


def prepare(root, java):
    patterns = [
        "stop_gained 1 HC HIGH NA NA", "frameshift_variant 1 LC HIGH NA NA",
        "missense_variant 0 NA MODERATE 20.01 0.1", "missense_variant 0 NA MODERATE 20 0.5",
        "missense_variant 0 NA MODERATE NA 0.51", "synonymous_variant 0 NA LOW NA NA",
    ]
    with (root/"variants.tsv").open("x", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow("id gene chr position consequence plof loftee vep_impact cadd_phred revel maf".split())
        for i, row in enumerate((root/"example_3chr.bim").read_text().splitlines()[:60]):
            chrom, name, _, pos, *_ = row.split()
            writer.writerow([name, "SET"+chrom, chrom, pos, *patterns[i % len(patterns)].split(), "NA"])
    java(["metabolite-masks", "build", "--input", "variants.tsv", "--plof-base", "vep-high",
          "--mask-five", "damaging-missense", "--bins", "0.5", "--out", "fixture"])


def compare(root, label):
    raw = (root/(label+"_Y1.regenie")).read_text().splitlines()
    ref = [dict(zip(raw[1].split(), row.split(), strict=True)) for row in raw[2:]]
    dest = root/("java-"+label)
    java = table(dest/"results.tsv")
    expected = {row["ID"]: row for row in ref}
    observed = {row["ID"]: row for row in java}
    check(len(expected) == len(ref) == len(java) == len(observed) > 0 and expected.keys() == observed.keys(),
          (label, "rows", expected.keys() ^ observed.keys()))
    errors = dict.fromkeys(FIELDS, 0.)
    for key, row in observed.items():
        other = expected[key]
        for field in "CHROM GENPOS ALLELE0 ALLELE1 N TEST".split():
            check(row[field] == other[field], (label, key, field, row[field], other[field]))
        for field in FIELDS:
            a, b = float(row[field]), float(other[field])
            check(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=5.1e-6, abs_tol=1e-12),
                  (label, key, field, a, b))
            errors[field] = max(errors[field], abs(a-b))

    literal = defaultdict(list)
    carried = 0
    for row in table(dest/"membership.tsv"):
        if row["ORIGIN"] == "carried_singleton":
            carried += 1
        else:
            literal[row["ID"]].append(row["VARIANT"])
    printed = {}
    for line in (root/(label+"_masks.snplist")).read_text().splitlines():
        key, chrom, pos, ids = line.split()
        check(key not in printed and ids.split(",") == literal[key], (label, key, ids, literal[key]))
        printed[key] = (chrom, pos)
    for key, row in observed.items():
        if literal[key]:
            check(printed.get(key) == (row["CHROM"], row["GENPOS"]), (label, key, "missing SNP list"))
        else:
            check(key not in printed and carried, (label, key, "unexpected empty bin"))
    if label == "rare-max":
        check(carried and observed["Z.T.0.005"]["N"] == "499" and "Z.C.all" in observed
              and "Z.C.singleton" not in observed and "Z.ZZ.5e-05" in observed, "Rare case coverage")
    if label in ("r010", "syn"):
        check(len(observed) == (12 if label == "r010" else 2), label)
    return dict(scores=len(observed), literal_snp_lists=len(printed), carried_memberships=carried,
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
    prepare(root, java)
    rare(root)
    common = ["--phenoFile", "phenotype.txt", "--covarFile", "covariates.txt", "--covarColList", "V1,V2,V3",
              "--phenoColList", "Y1", "--threads", "1", "--seed", "17", "--bsize", "100", "--par-region", "hg19", "--qt"]
    run([a.regenie, "--step", "1", "--bed", "example_3chr", *common, "--cv", "5", "--lowmem",
         "--lowmem-prefix", "lowmem", "--use-relative-path", "--out", "fit"])
    cases = {}

    def pair(label, rule="max", test="additive", bins=".002,.005,.5,1", mac=1, first=False, prefix=""):
        panel = "example_3chr" if prefix else "rare"
        sets, anno, masks = [prefix+x+".txt" for x in ("sets", "annotations", "masks")]
        run([a.regenie, "--step", "2", "--bed", panel, *common, "--pred", "fit_pred.list",
             "--minMAC", str(mac), "--set-list", sets, "--anno-file", anno, "--mask-def", masks,
             "--aaf-bins", bins, "--build-mask", rule, "--test", test, "--write-mask-snplist",
             "--strict-check-burden", "--out", label, *(["--ref-first"] if first else [])])
        log = (root/(label+".log")).read_text(encoding="utf8")
        check("sets with variants not in genetic data or annotation files" not in log,
              (label, "Check set membership and LF endings"))
        opts = ["regenie-tools", "--method", "burden-java", "--genotypes", panel, "--phenotypes", "phenotype.txt",
                "--phenotype-columns", "Y1", "--covariates", "covariates.txt", "--covariate-columns", "V1,V2,V3",
                "--loco", "fit_1.loco", "--allele-order", "first" if first else "last", "--min-mac", str(mac),
                "--set-list", sets, "--annotations", anno, "--masks", masks, "--mask-rule", rule,
                "--aaf-bins", bins, "--test", test]
        java([*opts, "--out", "java-"+label])
        cases[label] = compare(root, label)
        return opts

    r010 = pair("r010", bins="0.5", prefix="fixture/")
    pair("syn", bins="0.5", prefix="fixture/syn-")
    opts = pair("rare-max", bins="5e-05,.002,.005,.5,1")
    pair("mac", mac=5)
    pair("sum-mac", rule="sum", mac=5)
    pair("reverse", first=True)
    pair("sum", rule="sum")
    pair("comphet", rule="comphet")
    pair("dominant", test="dominant")
    pair("recessive", test="recessive")
    pair("compound-dominant", rule="comphet", test="dominant")
    pair("compound-recessive", rule="comphet", test="recessive")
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
    java([*sealed, "--out", "java-sealed"])
    for file in ("results.tsv", "membership.tsv", "sites.tsv", "excluded.tsv"):
        check(sha(root/"java-sealed"/file) == sha(root/"java-r010"/file), ("sealed model", file))
    with (model/"predictions/p0.loco").open("a") as stream:
        stream.write("\n")
    java([*sealed, "--out", "tampered"], 2)
    for option, value, code in [("--masks", "absent", 3), ("--mask-rule", "sum", 2), ("--aaf-bins", "1,all", 2)]:
        invalid = opts.copy()
        invalid[invalid.index(option)+1] = value
        java([*invalid, "--out", "negative"+option], code)
    return dict(regenie="4.1.3", fixtures=FIXTURES, cases=cases, sealed_tables_matched=4, exit_checks=[2, 3, 2, 2],
                scores=sum(x["scores"] for x in cases.values()),
                literal_snp_lists=sum(x["literal_snp_lists"] for x in cases.values()))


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
