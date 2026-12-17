# SPDX-License-Identifier: GPL-3.0-or-later
"""P169 published-output replay with pinned oncoEnrichR and an independent fitness fixture."""
import argparse
from collections import Counter
import csv
import hashlib
from io import BytesIO
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import openpyxl


URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11525171.1/41588_2024_1900_MOESM4_ESM.xlsx"
SHA = "47517ece44bcb4c055e07716d3db323935a22f75420b495ed44bb7f37c6a2602"
REV = "3a42581a7fdf90ff33d955b0b8135f71217412ec"
PINS = {
    "onc-utils.R": "cf82b44caea2434dc6cf9d4cecbf67576ade919229344a65fb0f8ccaba7bfc66",
    "onc-gene_fitness.R": "eccfae63201a71ef0fe0bb13539811fed67b7ca618df975bc7a39b4f435e954b",
    "onc-disease_drug.R": "5a6f72e763a3f22f015b9aff1335c80f63b59675acb8fadb81ebe64e8c465ccb",
}
REFERENCE = r'''options(stringsAsFactors=FALSE, digits=16)
for (p in c("assertthat","assertable","dplyr","lgr","stringr")) {
  if (!requireNamespace(p, quietly=TRUE)) stop(paste("Missing reference package", p))
}
src <- commandArgs(trailingOnly=TRUE)[[1]]
for (file in c("onc-utils.R", "onc-gene_fitness.R", "onc-disease_drug.R")) {
  source(file.path(src, file), encoding="UTF-8")
}
readtab <- function(name) read.delim(paste0(name, ".tsv"), check.names=FALSE, colClasses="character",
                                    na.strings=c("", "NA"), quote="\"", fileEncoding="UTF-8")
save_result <- function(name, data) {
  write.table(data, file=paste0(name, ".ref.tsv"), sep="\t", na="", row.names=FALSE,
              quote=TRUE, qmethod="double", fileEncoding="UTF-8")
}
g <- readtab("genes")
q <- as.character(g$symbol)
tract <- readtab("tractability")
priority <- readtab("priority")
fit <- readtab("fitness")
# The source requires the full database schema. Absent metadata remain missing.
db <- data.frame(symbol=q, targeted_cancer_drugs_lp=g$drugs_late_phase,
                 targeted_cancer_drugs_ep=g$drugs_early_phase)
for (name in c("entrezgene","oncogene","oncogene_confidence_level","tumor_suppressor",
               "tsg_confidence_level","cancer_driver","hgnc_id","tsg_support","oncogene_support",
               "driver_support","cancergene_evidence","go_term_link","name","gene_summary",
               "gene_biotype","genename","approved_drugs","num_go_terms","cancer_max_rank",
               "unknown_function_rank","has_gene_summary","ensembl_gene_id")) db[[name]] <- NA_character_
for (kind in c("AB","SM")) {
  key <- if (kind=="AB") "Antibody" else "Small molecules/compounds"
  detail <- tract[tract$drug_type==key,]
  idx <- match(q,detail$symbol)
  db[[paste0(kind,"_tractability_category")]] <- detail$category[idx]
  db[[paste0(kind,"_tractability_support")]] <- detail$support[idx]
}
drug <- target_drug_associations(q, genedb=db)
save_result("target_drugs",drug$target_drugs)
for (name in c("tractability_ab","tractability_sm")) {
  data <- drug[[name]]
  data$symbol <- sub("^<a [^>]*>(.*)</a>$","\\1",data$symbol)
  save_result(name,data)
}
priority$symbol <- factor(priority$symbol)
priority$gene_id <- NA_character_
priority$priority_score <- as.numeric(priority$priority_score)
scores <- get_target_priority_scores(q,depmapdb=list(target_priority_scores=priority))
save_result("priority",scores$targets)
stopifnot(scores$n_pri_targets==30)
# Synthetic model-level checks only. These scores never replace published counts.
fit$scaled_BF <- as.numeric(fit$scaled_BF)
for (name in c("model_id","loss_of_fitness","entrezgene","gene_id_project_score")) fit[[name]] <- NA_character_
hits <- get_fitness_lof_scores(c("X1", "X2"),depmapdb=list(fitness_scores=fit))
save_result("fitness",hits$targets[,c("symbol","model_name","scaled_BF","tissue","cancer_type",
                                     "sample_site","tissue_status","n_gene_tissue","n_gene")])
save_result("versions", data.frame(name=c("R","dplyr","lgr","stringr","assertthat","assertable"),
            version=c(as.character(getRversion()),vapply(c("dplyr","lgr","stringr","assertthat","assertable"),
                      function(x) as.character(packageVersion(x)),character(1)))))
'''


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def write(path, fields, records):
    with path.open("w", newline="", encoding="utf8") as f:
        tsv = csv.writer(f, delimiter="\t")
        tsv.writerow(fields)
        tsv.writerows(records)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sheets(root):
    with urlopen(URL, timeout=120) as response:
        raw = response.read()
    check(hashlib.sha256(raw).hexdigest() == SHA, "Unexpected workbook version")
    book = openpyxl.load_workbook(BytesIO(raw), data_only=True, read_only=True)
    try:
        def records(index, header, width):
            rows = list(book.worksheets[index].iter_rows(min_row=header+1, max_col=width, values_only=True))
            return [row for row in rows if any(x is not None for x in row)], len(rows)
        genes, _ = records(9, 7, 7)
        evidence, _ = records(10, 3, 4)
        scores, total = records(11, 5, 3)
    finally:
        book.close()
    check(len(genes) == len(set(r[0] for r in genes)) == 205, "Table 9 size")
    check(len(evidence) == 92 and len(set(r[0] for r in evidence)) == 75, "Table 10 size")
    check(len(scores) == 38 and total-len(scores) == 959, "Table 11 size")
    write(root/"genes.tsv", ["symbol", "drugs_late_phase", "drugs_early_phase", "reported_tractability",
                             "reported_priority", "gene_function", "depmap_cell_lines"], genes)
    write(root/"tractability.tsv", ["symbol", "category", "drug_type", "support"], evidence)
    write(root/"priority.tsv", ["symbol", "tumor_type", "priority_score"], scores)
    return genes, evidence, scores


def compare(args, root):
    for filename, pin in PINS.items():
        check(hashlib.sha256((args.source / filename).read_bytes()).hexdigest() == pin, "Restore " + filename)
    genes, evidence, scores = sheets(root)
    # Distinct synthetic query, separate from the 205 paper annotations.
    synthetic_header = ["symbol", "model_name", "scaled_BF", "tissue", "cancer_type", "sample_site", "tissue_status"]
    synthetic = [[symbol, model, score, tissue, "type1", "site1", "status1"]
                 for symbol, model, score, tissue in [
                     ("X1", "m.1", -2, "one"), ("X1", "m.2", -3, "two"),
                     ("X2", "m.3", -4, "one"), ("X1", "m.4", -2, "one"),
                     ("X2", "m.5", -1.999, "two"), ("X1", "m.6", None, "two"),
                     ("outside", "m.7", -3, "one")]]
    write(root/"fitness.tsv", synthetic_header, synthetic)
    write(root/"sim.tsv", ["symbol", "drugs_late_phase", "drugs_early_phase"], [["X1", "", ""], ["X2", "", ""]])
    script = root/"reference.R"
    script.write_text(REFERENCE, encoding="utf8")
    env = os.environ.copy()
    if (args.source.parent/"Rlib").is_dir():
        env["R_LIBS_USER"] = str(args.source.parent/"Rlib")
    env.update(TEMP=str(root), TMP=str(root), TMPDIR=str(root))
    if os.name == "nt":
        env.update(LANGUAGE="en", LANG="en_US", LC_ALL="")
    subprocess.run([args.rscript, "--vanilla", script, args.source], cwd=root, env=env, check=True, timeout=120)

    def command(name, table, *opts, status=0):
        output = root/name
        proc = subprocess.run([args.java, "-jar", args.jar, "cancer-profiles", "annotate", "--input",
                               root/table, *opts, "--out", output, "--no-config", "--no-log"], cwd=root,
                              timeout=120, capture_output=True, text=True)
        check(proc.returncode == status, proc.stdout + proc.stderr)
        check(json.loads((output/"analysis-status.json").read_text())["exit_code"] == status, "status")
        if status:
            marker = {2: "FAIL2", 3: "SKIP3"}[status]
            check(marker in proc.stderr and marker in (output/"WARNINGS.md").read_text(), name + " warning")
            check(not any(output.glob("*.tsv")), name + " partial result")
        return output

    output = command("annotations", "genes.tsv", "--tractability", root/"tractability.tsv",
                     "--priority", root/"priority.tsv")
    control = command("simulation", "sim.tsv", "--fitness", root/"fitness.tsv")
    command("missing", "absent.tsv", status=3)
    write(root/"dup.tsv", ["symbol"], [["X1"], ["X1"]])
    command("duplicate", "sim.tsv", "--query", root/"dup.tsv", status=2)

    matches = {}
    for name in ("target_drugs", "tractability_ab", "tractability_sm", "priority", "fitness"):
        reference = read(root/(name + ".ref.tsv"))
        actual = read((control if name == "fitness" else output)/(name + ".tsv"))
        check(len(reference) == len(actual) > 0, name + " size")
        for i, (old, new) in enumerate(zip(reference, actual), 1):
            check(old.keys() == new.keys(), name + " headers")
            for key, expected in old.items():
                if key in ("priority_score", "scaled_BF"):
                    check(float(expected) == float(new[key]), f"{name} {i} {key}")
                else:
                    check(expected == new[key], f"{name} {i} {key}")
        matches[name] = len(actual)

    profiles = read(output/"profiles.tsv")
    check(len(profiles) == 205, "profile count")
    for original, record in zip(genes, profiles):
        check(record["symbol"] == original[0] and record["matched"] == "true", "symbol order")
        for key, cell in zip(("gene_function", "depmap_cell_lines", "reported_tractability", "reported_priority"),
                             (original[5], original[6], original[3], original[4])):
            check(record[key] == ("" if cell is None else str(cell)), key)
        check(record["fitness_rows"] == "", "No published cell-line scores supplied")
        check(int(record["tractability_rows"]) == sum(r[0] == original[0] for r in evidence), "modality count")
        check(int(record["priority_rows"]) == sum(r[0] == original[0] for r in scores), "priority count")
    audit = read(output/"summary_check.tsv")
    check(len(audit) == len(genes), "summary count")
    for g, record in zip(genes, audit):
        categories = {r[1] for r in evidence if r[0] == g[0]}
        expected = {g[3]} if g[3] else set()
        status = "match" if expected == categories else "summary_subset" if expected < categories else "different"
        check(record["category_check"] == status, "summary vs modality detail")
        check(record["priority_check"] == "match", "tumor summary after label reconciliation")
    genes_with_drugs = read(output/"target_drugs.tsv")
    late = sum(bool(r["drugs_late_phase"]) for r in genes_with_drugs)
    early = sum(bool(r["drugs_early_phase"]) for r in genes_with_drugs)
    counts = sum(bool(r["depmap_cell_lines"]) for r in profiles)
    check((late, early, counts) == (2, 9, 35), "phase and count columns")
    return dict(real_data="published ST9-11 output replay", profile_rows=len(profiles),
                late=late, early=early, reported_depmap_counts=counts,
                tractability=Counter(r["category_check"] for r in audit),
                priority_tumors=Counter(r[1] for r in scores), priority_blank_rows=959,
                original_R_matching_rows=matches, fitness_fixture="separate synthetic controls",
                versions={r["name"]: r["version"] for r in read(root/"versions.ref.tsv")},
                missing_input=3, duplicate_query=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out", "rscript"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    for key, value in vars(args).items():
        setattr(args, key, value.absolute())
    check(not args.out.exists(), "Use a fresh report path")
    scratch = args.source.parent.parent / "cancer" if args.source.name == "study" else None
    with TemporaryDirectory(dir=scratch if scratch and scratch.is_dir() else None) as temp:
        result = compare(args, Path(temp))
    with args.jar.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    result.update(command="cancer-profiles", status="PASS", jar_sha256=digest, source_commit=REV,
                  source_sha256=PINS, workbook_sha256=SHA, workbook=URL, openpyxl=openpyxl.__version__)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(result, f, sort_keys=True, indent=2)
        f.write("\n")
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
