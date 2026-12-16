# SPDX-License-Identifier: GPL-3.0-or-later
# Only called by verify.py after the four upstream files pass their SHA-256 checks.
options(digits = 17)
provider <- commandArgs(trailingOnly = TRUE)[1]
ptsd <- read.delim("ptsd.tsv", stringsAsFactors = FALSE)
mdd <- read.delim("mdd.tsv", stringsAsFactors = FALSE)
celltype <- ptsd$Celltype[1]
study <- readLines(file.path(provider, "study.R"), warn = FALSE)
eval(parse(text = study[98:122]))
for (sourceName in c("ptsd", "mdd")) {
    genes <- get(paste0(sourceName, "_list"))
    genes <- genes[order(-genes$DDE), ]
    write.table(genes, paste0(sourceName, "-rank.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

# The publication names Bioconductor's RRHO. Keep its functions in a separate environment.
legacy <- new.env()
source("ExpressionAnalysis.R", local = legacy)
forward <- legacy$RRHO(ptsd_list, mdd_list, stepsize = 20, alternative = "enrichment",
                       plots = FALSE, log10.ind = TRUE)
# The study script runs these RRHO2 calls. Set the two display labels directly to avoid glue.
source(file.path(provider, "numericListOverlap.R"))
source(file.path(provider, "RRHO2_initialize.R"))
callAt <- function(line) {
    cmd <- parse(text = study[line])[[1]][[3]]
    stopifnot(identical(cmd[[1]], as.name("RRHO2_initialize")))
    cmd$labels <- paste(c("PTSD", "MDD"), celltype)
    eval(cmd)
}
fisher <- callAt(125)
hyper <- callAt(131)
for (metric in c("hyper", "fisher")) {
    obj <- get(metric)
    for (q in c("uu", "dd", "ud", "du")) {
        ids <- obj[[paste0("genelist_", q)]][[paste0("gene_list_overlap_", q)]]
        writeLines(as.character(ids), paste(metric, q, "txt", sep = "."))
    }
}
both <- which(!is.na(hyper$hypermat), arr.ind = TRUE)
stopifnot(identical(is.na(hyper$hypermat), is.na(fisher$hypermat)),
          nrow(both) == length(forward$hypermat))
grid <- data.frame(row = both[,1], column = both[,2],
                   forward_overlap = as.vector(forward$hypermat.counts),
                   forward_neg_log10_p = as.vector(forward$hypermat),
                   neg_log10_p = hyper$hypermat[both], log10_odds = fisher$hypermat[both])
write.table(grid, "reference.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(R.version.string, "r-version.txt")
