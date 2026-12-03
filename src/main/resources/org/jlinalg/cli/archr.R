# SPDX-License-Identifier: GPL-3.0-or-later
# Run in the private staging directory. The input fragment file is read-only.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 5)
input <- args[[1]]
sample <- args[[2]]
profile <- args[[3]]
threads <- as.integer(args[[4]])
out <- normalizePath(args[[5]], mustWork=TRUE)
required <- c("ArchR", "BSgenome.Hsapiens.UCSC.hg38")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
skip <- function(message) {
    writeLines(message, file.path(out, "skip.txt"))
    quit(status=0)
}
if (length(missing)) skip(paste("Install", paste(missing, collapse=", "), "in the selected R environment."))
if (as.character(packageVersion("ArchR")) != "1.0.3") skip("Install the qualified ArchR version 1.0.3.")
suppressPackageStartupMessages(library(ArchR))
set.seed(1)
addArchRThreads(threads=threads)
addArchRGenome("hg38", install=FALSE)
intestinal <- identical(profile, "intestinal")
arrows <- createArrowFiles(inputFiles=input, sampleNames=sample, outputNames=sample,
    minFrags=if (intestinal) 5000 else 1000, minTSS=if (intestinal) 6 else 4,
    addTileMat=TRUE, addGeneScoreMat=TRUE)
stopifnot(length(arrows) == 1, file.exists(arrows))
score.args <- list(input=arrows, k=10, knnMethod="UMAP", LSIMethod=1)
if (intestinal) score.args <- c(score.args, list(nTrials=10, dimsToUse=2:50, force=TRUE))
do.call(addDoubletScores, score.args)
proj <- ArchRProject(ArrowFiles=arrows, outputDirectory="project", copyArrows=FALSE)
columns <- c("Sample","nFrags","TSSEnrichment","DoubletEnrichment","DoubletScore")
cells <- as.data.frame(getCellColData(proj, columns))
options(digits=17)
write.table(data.frame(cell=rownames(cells),cells,check.names=FALSE), file.path(out,"cells.tsv"),
    sep="\t", quote=FALSE, row.names=FALSE)
qc <- switch(profile,
    "reproductive-paper" = cells$nFrags >= 3500 & cells$TSSEnrichment >= 10,
    "reproductive-notebook" = log10(cells$nFrags) >= 3.25 & cells$TSSEnrichment >= 8,
    "intestinal" = cells$nFrags >= 5000 & cells$TSSEnrichment >= 6,
    stop("Unknown study profile"))
if (!any(qc)) stop("No cells passed the selected study QC thresholds.")
proj <- proj[rownames(cells)[which(qc)], ]
proj <- filterDoublets(proj, filterRatio=if (intestinal) 2 else 1)
writeLines(getCellNames(proj), file.path(out, "upstream-retained.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
stopifnot(file.rename(arrows, file.path(out,"scored.arrow")))
