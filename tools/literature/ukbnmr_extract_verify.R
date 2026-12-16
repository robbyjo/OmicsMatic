# Build paper-aligned R010 headers and a ukbnmr 2.2 reference result on each input.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ukbnmr))
stopifnot(as.character(packageVersion("ukbnmr")) == "2.2")
work <- args[1]
dir.create(work, recursive=TRUE, showWarnings=FALSE)
save_table <- function(x, name) fwrite(x, file.path(work, name), sep="\t", na="NA", quote="auto")
expected <- function(name) {
  input <- fread(file.path(work, paste0(name, ".tsv")), na.strings="NA", check.names=FALSE)
  save_table(extract_biomarkers(input), paste0(name, "-reference.tsv"))
}

# Release example has permuted columns and deliberately missing measurements.
save_table(ukbnmr::test_data, "release.tsv")
expected("release")

# Actual healthy-donor concentration data with anonymized ordinal IDs.
measured <- fread(args[2], check.names=FALSE, na.strings="NA")
stopifnot(nrow(measured) == 844L, all(measured$visit_index == 0L))
dictionary <- as.data.frame(ukbnmr::nmr_info)
labels <- setdiff(names(measured), c("eid","visit_index"))
ids <- dictionary$UKB.Field.ID[match(labels, dictionary$Biomarker)]
stopifnot(!anyNA(ids), !anyDuplicated(ids))
raw <- copy(measured)[rev(seq_len(nrow(measured))), c("eid", labels), with=FALSE]
setnames(raw, labels, paste0(ids, "-0.0"))
save_table(raw, "donors.tsv")
expected("donors")
ukbtools <- copy(raw)
setnames(ukbtools, names(raw)[-1], paste0("field_f", ids, "_0_0"))
save_table(ukbtools, "ukbtools.tsv")
expected("ukbtools")
rap <- copy(raw)
setnames(rap, names(raw)[-1], paste0("p", ids, "_i0"))
save_table(rap, "rap.tsv")
setnames(rap, gsub("p(\\d+)_i(\\d+)", "f.\\1.\\2.0", names(rap)))
save_table(rap, "r010.tsv")
expected("r010")
save_table(measured, "processed.tsv")
expected("processed")

# Full dictionary and repeat visits are software controls, independent of the donor assay.
fields <- na.omit(dictionary$UKB.Field.ID)
control <- data.table(eid=c(99, 2, 12, 1))
for (visit in 0:1) for (i in seq_along(fields)) {
  control[, (paste0(fields[i], "-", visit, ".0")) := c(i + visit, NA_real_, 0, i/100)]
}
save_table(control, "dictionary.tsv")
expected("dictionary")
