"""Validate SPEAQeasy sample concordance against the study-cited R vignette on synthetic data."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import re
import subprocess

SOURCE = "2f82cb61ac1bf6add402a2e8a7b48ed40359225f7f49c6be97b1c24a30af2180"


def check(test, message):
    if not test:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def fixture(folder):
    rng = random.Random(154009)
    n = 42
    with (folder/"samples.tsv").open("x") as f:
        print("assay\tsample\tdonor", file=f)
        for assay in ("DNA", "RNA"):
            for i in range(n):
                print(assay, f"{assay}_{i}", f"D{(i if i < 40 else i - 36)}", sep="\t", file=f)
    panels = {}
    header = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for assay in ("DNA", "RNA"):
        ids = [f"{assay}_{i}" + ("_read" if assay == "RNA" else "") for i in range(n)]
        panels[assay] = [header + "\t" + "\t".join(ids)]
    for k in range(1, 756):
        gt = [rng.randrange(3) for _ in range(n)]
        for assay in panels:
            if (assay == "DNA" and k > 709) or (assay == "RNA" and k <= 53):
                continue
            fields = ["1", str(k), f"m{k}", "A", ("T,C" if k % 41 == 0 else "T"), ".", ".", ".", "GT:DP"]
            for i in range(n):
                donor = i if i < 40 else i-36
                if i in (8, 9) and assay == "RNA":
                    donor = 17-i
                if i == 40 and assay == "DNA":
                    donor = 12
                if i == 41 and assay == "RNA":
                    donor = 6
                value = gt[donor] if rng.random() > .03 else rng.randrange(3)
                if i == 39:
                    value = 1
                if assay == "DNA":
                    call = ("0|0", ("1|0" if i % 2 else "0|1"), "1|1")[value]
                    if rng.random() < .07:
                        call = ".|."
                else:
                    call = ("0/0", "0/1", "1/1")[value]
                    if rng.random() < .12:
                        call = "./."
                if k % 41 == 0 and i == 13:
                    call = "0|2" if assay == "DNA" else "2/2"
                fields.append(call + ":24")
            panels[assay].append("\t".join(fields))
    for assay, data in panels.items():
        (folder/(assay+".vcf")).write_text("##fileformat=VCFv4.2\n"+"\n".join(data)+"\n")


def oracle(source, folder, rscript):
    # Only the pinned, reviewed numerical chunks run. Local shims replace file import,
    # display functions and tidyr's known three-component synthetic name split.
    check(sha(source) == SOURCE, "Use the exact pinned swap_speaqeasy.Rmd")
    rmd = source.read_text(encoding="utf8")
    chunks = dict(re.findall(r"^~~~\{r ([a-zA-Z0-9_]+),[^\n]*\}\n(.*?)^~~~", rmd.replace(chr(96)*3, "~~~"), re.M | re.S))
    prologue = r'''
options(stringsAsFactors=FALSE, digits=17)
read_calls <- function(path) {
  a <- read.delim(path, skip=1, check.names=FALSE, colClasses="character")
  calls <- as.matrix(a[,10:ncol(a)])
  calls[] <- sub(":.*", "", calls)
  rownames(calls) <- a$ID
  calls
}
snpsGeno_example <- read_calls("DNA.vcf")
Geno_speaqeasy <- read_calls("RNA.vcf")
geno <- function(x) list(GT=x)
corner <- function(x) invisible(NULL)
separate <- function(x, ..., sep) {
  ids <- strsplit(x$a, sep, fixed=TRUE)
  data.frame(a=sapply(ids, "[", 1L), b=sapply(ids, "[", 2L))
}
map <- read.delim("samples.tsv")
d <- subset(map, assay=="DNA")
r <- subset(map, assay=="RNA")
brain_sentrix <- data.frame(ID=d$sample, BrNum=d$donor, Batch=1)
pd_example <- data.frame(SAMPLE_ID=r$sample, BrNum=r$donor)
'''
    core = ["data_prep_speaqeasy", "cor_speaqeasy", "data_prep_genotypes",
            "make_table_genotypes", "check_for_swaps_correlations_genotypes",
            "format_genotype_data_sets", "subset_genotype_data_sets",
            "make_correlation_genotype_speaqeasy", "make_corlong3_table"]
    lines = [prologue] + [chunks[key] for key in core]
    for name, key in [("DNA_DNA", "check_swaps_genotype_data_sets"),
                      ("RNA_RNA", "check_swaps_speaqeasy_data_sets"), ("DNA_RNA", "check_mismatches")]:
        lines.append(f'cmd <- parse(text={json.dumps(chunks[key])})')
        lines.append(f'''
alerts <- lapply(cmd, function(x) eval(x, envir=.GlobalEnv))
for (i in 1:2) {{
    a <- alerts[[length(alerts)-2+i]]
    write.table(a[!is.na(a$cor),c("rowSample","colSample")],
        paste0("{name}", i, ".tsv"), quote=FALSE, sep="\\t", row.names=FALSE)
}}
''')
    lines.append(r'''
z <- list(DNA_DNA=correlation_genotype, RNA_RNA=speaqeasy_Cor, DNA_RNA=correlation_genotype_speaq)
nn <- list(crossprod(!is.na(Geno_example)), crossprod(!is.na(Geno_speaqeasy)),
           crossprod(!is.na(snpsGeno_subset), !is.na(Geno_speaqeasy_subset)))
stopifnot(nrow(snpsGeno_subset) == 656, identical(rownames(snpsGeno_subset),rownames(Geno_speaqeasy_subset)))
for (i in 1:3) {
    a <- z[[i]]
    b <- data.frame(row_sample=rep(rownames(a),times=ncol(a)),col_sample=rep(colnames(a),each=nrow(a)),
                    pearson=as.numeric(a),signif3=signif(as.numeric(a),3),paired=as.numeric(nn[[i]]))
    write.table(b, paste0(names(z)[i],".tsv"), quote=FALSE, sep="\t", row.names=FALSE)
}
''')
    script = folder/"reference.R"
    script.write_text("\n".join(lines), encoding="utf8")
    p = subprocess.run([rscript, "--vanilla", script], cwd=folder, capture_output=True, timeout=90)
    check(p.returncode == 0, p.stderr[-700:])


def compare(out, folder):
    flags = []
    observed = rows(out/"correlations.tsv")
    check(len(observed) == 3*42*42, "missing correlation rows")
    undefined = 0
    zero_differences = 0
    for index, name in enumerate(("DNA_DNA", "RNA_RNA", "DNA_RNA")):
        expected = rows(folder/(name+".tsv"))
        calls = {}
        for i, action in enumerate(["failed_match", "unexpected_match"], 1):
            for row in rows(folder/f"{name}{i}.tsv"):
                calls[row["rowSample"], row["colSample"]] = action
        for i, row in enumerate(expected):
            got = observed[index*42*42+i]
            ids = (row["row_sample"], row["col_sample"])
            check((got["matrix"], got["row_sample"], got["col_sample"]) == (name, *ids), "correlation order")
            check(int(got["markers"]) == (709, 702, 656)[index], "panel size")
            check(got["paired"] == row["paired"], "pair count")
            if row["pearson"] == "NA":
                check(got["pearson"] == got["signif3"] == "NA" and got["decision"] == "undefined", "undefined")
                undefined += 1
                continue
            check(abs(float(row["pearson"])-float(got["pearson"])) < 1e-12, ("Pearson", name, ids))
            if float(got["signif3"]) != float(row["signif3"]):
                # Exact integral cross products can cancel where R has residual roundoff.
                check(float(got["signif3"]) == 0 and abs(float(row["signif3"])) < 1e-15, ("signif3", row, got))
                zero_differences += 1
            decision = calls.get(ids, "boundary" if float(row["signif3"]) == .8 else "not_flagged")
            check(got["decision"] == decision, (name, ids, decision))
            if ids in calls:
                flags.append(got)
    check(flags == rows(out/"flags.tsv") and flags and undefined, "flag comparison")
    return dict(matrix_rows=len(observed), flagged=len(flags), undefined=undefined,
                zero_roundoff_differences=zero_differences, shared_markers=656, samples_per_assay=42, tolerance=1e-12)


def main():
    parser = argparse.ArgumentParser()
    for name in ("java", "jar", "source", "work", "receipt", "rscript"):
        parser.add_argument("--"+name, type=Path, required=True)
    opt = parser.parse_args()
    folder = opt.work.resolve()
    folder.mkdir()
    fixture(folder)
    oracle(opt.source/"swap_speaqeasy.Rmd", folder, opt.rscript.resolve())
    jar = opt.jar.resolve()
    outcomes = {}

    def run(name, expected, rna, *args):
        out = folder/name
        p = subprocess.run([opt.java.resolve(), "-jar", jar, "speaqeasy", "concordance", "--rna", rna,
                            "--dna", "DNA.vcf", "--samples", "samples.tsv", "--rna-ids", "example", *args,
                            "--out", out, "--no-config", "--no-log"], cwd=folder, capture_output=True, timeout=120)
        check(p.returncode == expected, (name, p.stderr[-550:]))
        check(json.loads((out/"analysis-status.json").read_bytes())["exit_code"] == expected, name)
        if expected:
            check(not list(out.glob("*.tsv")), "partial output")
            check(("SKIP3" if expected == 3 else "FAIL2") in (out/"WARNINGS.md").read_text(), name)
        outcomes[name] = expected
        return out

    answer = compare(run("matched", 0, "RNA.vcf"), folder)
    run("missing", 3, "absent.vcf")
    data = (folder/"RNA.vcf").read_text().splitlines()
    data[2], data[3] = data[3], data[2]
    (folder/"unordered.vcf").write_text("\n".join(data)+"\n")
    run("order", 2, "unordered.vcf")
    check(compare(run("explicit", 0, "unordered.vcf", "--align", "by-id"), folder) == answer, "reordering")
    receipt = dict(jar_sha256=sha(jar), source_sha256=SOURCE, comparison=answer, fixture="synthetic", exits=outcomes)
    with opt.receipt.open("x", encoding="utf8") as f:
        json.dump(receipt, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
