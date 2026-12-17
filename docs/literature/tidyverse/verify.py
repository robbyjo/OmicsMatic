"""Verify R018 preparation against the deposited R expressions on synthetic records."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

ARCHIVE = "b90c546b173736afe7d8c558392736247e40ae83be44d9bfb9fc4ee43ab54056"
SOURCE = "https://zenodo.org/api/records/20038793/files/scripts.zip/content"
SCRIPTS = {
    "msk": "scripts/1.1.prepare_msk_met.R",
    "dfci": "scripts/1.2.prepare_dfci.R",
    "survival": "scripts/4.survival_analysis.R",
    "propensity": "scripts/6.metastatic_propensity.R",
}
PATHS = {"msk": ("msk_met_2021", "data_clinical_sample.txt", "data_mutations.txt"),
         "dfci": ("dfci", "data_samples.txt", "data_mutations_extended.txt")}
LABELS = ("COAD READ COADREAD IDC ILC HGSOC CCOV LGSOC CCBOV UEC USC UCS PAAD PANET LUAD LUNE "
          "UTUC BLCA SKCM MUP CSCC UM ARMM HNMUCM VMM URMM ESMM HCC IHCH GBC EHCH GBAD OTHER NA").split()

R = r"""
suppressPackageStartupMessages({library(dplyr); library(readr)})
options(digits=17, readr.show_col_types=FALSE)
save_table <- function(x, name) {
    if ("VAF" %in% names(x)) x$VAF <- as.character(x$VAF)  # keep NaN distinct from NA
    write.table(x, file=name, quote=FALSE, row.names=FALSE, sep="\t")
}
for (cohort in c("msk","dfci")) {
    source(paste0(cohort, ".R"), local=TRUE)
    save_table(data_mutations, paste0(cohort,"-genomic.tsv"))
    save_table(tibble(sample=ok_samples), paste0(cohort,"-ok_samples.tsv"))
    save_table(selected, paste0(cohort,"-clinical.tsv"))
}
x <- read_tsv("classified.tsv")
source("survival.R",local=TRUE)
save_table(prepare_input(x,"G1:h","OTHER"),"ref-survival.tsv")
source("propensity.R",local=TRUE)
save_table(what,"ref-propensity.tsv")
writeLines(c(as.character(getRversion()),as.character(packageVersion("dplyr")),
             as.character(packageVersion("readr"))),"versions.txt")
"""


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(data)
    return digest.hexdigest()


def write(file, rows, metadata=False):
    with file.open("w", encoding="utf-8", newline="") as stream:
        if metadata:
            stream.write("# synthetic\n" * 4)
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def fixture(d):
    for cohort, (folder, sample_file, variant_file) in PATHS.items():
        path = d/"data"/folder
        path.mkdir(parents=True)
        dfci = cohort == "dfci"
        patients = [["PATIENT_ID", "SEX", "SITE"], ["Unused", "X", "Site0"]]
        samples = [["PATIENT_ID", "SAMPLE_ID", "TUMOR_PURITY",
                    "ONCOTREE_PRIMARY_DIAGNOSIS" if dfci else "ONCOTREE_CODE", "followup", "SITE"]]
        mutations = [["Chromosome", "Tumor_Sample_Barcode", "Hugo_Symbol", "Start_Position",
                      "End_Position", "t_alt_count", "t_ref_count", "Reference_Allele",
                      "Tumor_Seq_Allele1", "Amino_Acid_Change" if dfci else "HGVSp_Short", "extra"]]
        for i in range(len(LABELS) + 8):
            patient, sample = f"P{i//2}", f"S{i}"
            if i % 2 == 0 and i > 0:
                patients.append([patient, "X", f"Site{i%3}"])
            purity = {34: 10, 35: 0, 36: "NA", 37: 10.1}.get(i, 67)
            samples.insert(1, [patient, sample, purity, LABELS[i % len(LABELS)], "unknown", f"lab{i%2}"])
            for j in range(1 if i == 41 else 2):
                nv, nr = {38: (0, 8), 39: (0, 0), 40: ("NA", 2)}.get(i, (j+1, 5))
                mutations.append(["X", sample, "G1", 101, 102, nv, nr, "A", "T", "p.test", "v"])
        mutations.append(["X", "NoClinical", "G2", 105, 105, 3, "NA", "C", "G", "p.example", "v"])
        write(path/"data_clinical_patient.txt", patients, True)
        write(path/sample_file, samples, True)
        write(path/variant_file, mutations)

    data = [["sample", "tumor_type", "gene", "class", "genotype", "type", "MET_COUNT", "id", "marker"]]
    for label, size, genotype in [("BRCA:IDC Test", 100, "x"), ("LUAD", 101, "KRAS EGFR"),
                                  ("LUAD", 99, "KRAS"), ("LUAD", 100, "EGFR"), ("LUAD", 100, "x")]:
        for i in range(size):
            row = [f"S{i}", label, "G2", "NA" if i == 17 else ["BK","PMK","PWK"][i%3], genotype, "Primary",
                   "NA" if i == 0 else i%2, "unused", "f"]
            data.append(row)
            if i % 5 == 0:
                data.append(row)
    for i, (sample, gene, label, genotype) in enumerate([
            ("Y","G1:h","PWK","G1"), ("A","G1:h","BK","G1"), ("Y","G1:h","PMK","G1"),
            ("Y","G1:h","PMK","G1"), ("M","G7","BK","G7"), ("M","G8","PMK","G8"),
            ("P","G10","BK","G10"), ("B","G2","PWK","G2")]):
        data.append([sample, "OTHER", gene, label, genotype, "Metastasis", 1, "u", f"r{i}"])
    write(d/"classified.tsv", data)


def oracle(d, args):
    archive = args.source/"scripts.zip"
    if sha(archive) != ARCHIVE:
        raise ValueError("Restore the pinned R018 scripts.zip")
    with zipfile.ZipFile(archive) as z:
        for name, path in SCRIPTS.items():
            lines = z.read(path).decode("utf-8").splitlines()
            if name in PATHS:
                # Evaluate the clinical_data argument of init() without invoking INCOMMON.
                end, clinical = (116,125) if name == "msk" else (131,140)
                block = lines[8:end] + ["selected = " + "\n".join(lines[clinical-1:clinical+1]).split("=",1)[1]]
            elif name == "survival":
                block = lines[93:119]
            else:
                block = lines[9:77]
            (d/(name+".R")).write_text("\n".join(block)+"\n", encoding="utf-8")
    (d/"reference.R").write_text(R, encoding="utf-8")
    env = dict(os.environ, LC_ALL="C")
    if (args.source/"Rlib").is_dir():
        env["R_LIBS_USER"] = str(args.source/"Rlib")
    subprocess.run([args.rscript, "--vanilla", "reference.R"], cwd=d, env=env, check=True, timeout=120)


def compare(reference, actual):
    expected, observed = read(reference), read(actual)
    if len(expected) != len(observed) or len(expected) <= 1 or observed[0] != expected[0]:
        raise ValueError(f"{actual.name} shape/order {len(expected)}, {len(observed)}, {expected[0]}, {observed[0]}")
    numeric = {"purity", "TUMOR_PURITY", "VAF"}
    maxdiff = 0.0
    for i, (left, right) in enumerate(zip(expected[1:], observed[1:]), 1):
        if len(left) != len(expected[0]) or len(left) != len(right):
            raise ValueError("Wrong number of columns")
        for key, a, b in zip(expected[0], left, right):
            if a == b:
                continue
            if key in numeric and math.isclose(float(a),float(b),rel_tol=0,abs_tol=1e-12):
                maxdiff = max(maxdiff, abs(float(a)-float(b)))
            else:
                raise ValueError(f"{actual.name} row {i} {key}: R {a}, Java {b}")
    return dict(rows=len(expected)-1, fields=(len(expected)-1)*len(expected[0]), max_abs_error=maxdiff)


def verify(d, args):
    fixture(d)
    oracle(d, args)
    comparisons = {}

    def invoke(name, cmd, status=0):
        command = [args.java, "-jar", str(args.jar), "tidyverse", *cmd, "--out", name, "--no-config", "--no-log"]
        result = subprocess.run(command, cwd=d, capture_output=True, text=True, timeout=120)
        root = d/name
        if result.returncode != status or json.loads((root/"analysis-status.json").read_text())["exit_code"] != status:
            raise RuntimeError(result.stdout + result.stderr)
        if status:
            tag = {2:"FAIL2", 3:"SKIP3"}[status]
            if tag not in result.stderr or tag not in (root/"WARNINGS.md").read_text() or list(root.glob("*.tsv")):
                raise ValueError("Missing diagnostic or partial results")

    for cohort, (folder, samples, mutations) in PATHS.items():
        path = Path("data")/folder
        invoke(cohort, ["prepare", "--cohort", cohort, "--patients", str(path/"data_clinical_patient.txt"),
                        "--samples", str(path/samples), "--mutations", str(path/mutations)])
        for name in ("genomic.tsv","clinical.tsv","ok_samples.tsv"):
            comparisons[cohort+"-"+name] = compare(d/(cohort+"-"+name),d/cohort/name)
    for op in ("survival","propensity"):
        cmd = [op,"--classified","classified.tsv"]
        if op == "survival":
            cmd += ["--gene","G1:h","--tumor-type","OTHER"]
        invoke(op, cmd)
        comparisons[op] = compare(d/("ref-"+op+".tsv"), d/op/(op+".tsv"))
    invoke("missing", ["propensity","--classified","none.tsv"], 3)
    invoke("bad", ["propensity","--classified","msk/clinical.tsv"], 2)
    return dict(jar_sha256=sha(args.jar), source=SOURCE, source_sha256=ARCHIVE, package="tidyverse",
                versions=dict(zip(["R","dplyr","readr"],(d/"versions.txt").read_text().splitlines())),
                comparison=comparisons, synthetic=True, controls=["SKIP3","FAIL2"],
                total_fields=sum(c["fields"] for c in comparisons.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--source", type=lambda p: Path(p).resolve(), required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.out.parent) as scratch:
        report = verify(Path(scratch).resolve(), args)
    args.out.write_text(json.dumps(report, sort_keys=True, indent=2, allow_nan=False)+"\n", encoding="utf-8")
