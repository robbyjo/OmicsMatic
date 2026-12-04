#!/usr/bin/env Rscript
# Run the exact modern parameter-object call on the source-ordered numeric matrix.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(2L, 3L))
if (length(args) == 3L) .libPaths(c(normalizePath(args[3]), .libPaths()))
work <- normalizePath(args[1])
dest <- args[2]
stopifnot(dir.create(dest))
suppressPackageStartupMessages(library(GSVA))
stopifnot(as.character(packageVersion("GSVA")) == "2.6.15")
inputs <- readRDS(file.path(work, "original-input.rds"))
mat <- inputs$matrix
lists <- inputs$gene_sets
author <- readLines(file.path(work, "sources/MDM_ActivationConditions_Analysis.R"), warn=FALSE)
a <- match("gsvaPar <- gsvaParam(mat, lists, maxSize=2000)", author)
b <- match("macs.gsva=gsva(gsvaPar)", author)
stopifnot(!is.na(a), b == a+1L)
eval(parse(text=author[a:b]))
stopifnot(is.matrix(macs.gsva), all(is.finite(macs.gsva)), nrow(macs.gsva) == 2L, ncol(macs.gsva) == 67L,
          identical(rownames(macs.gsva), names(lists)), identical(colnames(macs.gsva), colnames(mat)))
out <- data.frame(sample_id=colnames(mat), check.names=FALSE)
for (nm in rownames(macs.gsva)) out[[nm]] <- sprintf("%.17g", macs.gsva[nm, ])
write.table(out, file.path(dest, "scores.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
interesting <- intersect(slotNames(gsvaPar), c("kcdf", "kcdfNoneMinSampleSize", "tau", "maxDiff", "absRanking", "minSize", "maxSize", "sparse", "checkNA", "use", "anyNA", "didCheckNA"))
params <- lapply(interesting, function(s) slot(gsvaPar, s))
names(params) <- interesting
details <- list(version=as.character(packageVersion("GSVA")), R=R.version.string, parameters=params,
                matrix_type=typeof(mat), compared_source_lines_1based=c(a,b),
                organism="Homo sapiens", samples=ncol(mat), features=nrow(mat),
                retained_gene_sets=rownames(macs.gsva), matched_gene_set_sizes=lengths(lapply(lists, intersect, rownames(mat))),
                finite_values=sum(is.finite(macs.gsva)))
jsonlite::write_json(details, file.path(dest, "runtime.json"), auto_unbox=TRUE, pretty=TRUE, digits=16)
