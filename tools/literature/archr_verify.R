# Compare the published thresholds on a scored Arrow using the original package.
# Run in a new scratch directory with study, scored Arrow and destination as arguments.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3, args[[1]] %in% c("intestinal","reproductive"))
suppressPackageStartupMessages(library(ArchR))
stopifnot(as.character(packageVersion("ArchR"))=="1.0.3")
addArchRGenome("hg38",install=FALSE)
addArchRThreads(1)
p <- ArchRProject(ArrowFiles=normalizePath(args[[2]]), outputDirectory="verify-project", copyArrows=FALSE)
out <- normalizePath(args[[3]])
expected <- c("TileMatrix","GeneScoreMatrix")
stopifnot(all(expected %in% getAvailableMatrices(p)))
metadata <- as.data.frame(getCellColData(p,c("Sample","nFrags","TSSEnrichment","DoubletEnrichment","DoubletScore")))
profiles <- if (args[[1]]=="intestinal") "intestinal" else c("reproductive-paper","reproductive-notebook")
for (profile in profiles) {
    keep <- switch(profile, intestinal=metadata$nFrags>=5000 & metadata$TSSEnrichment>=6,
                   "reproductive-paper"=metadata$nFrags>=3500 & metadata$TSSEnrichment>=10,
                   "reproductive-notebook"=log10(metadata$nFrags)>=3.25 & metadata$TSSEnrichment>=8)
    filtered <- filterDoublets(p[rownames(metadata)[keep],],filterRatio=if (profile=="intestinal") 2 else 1)
    writeLines(getCellNames(filtered),file.path(out,paste0(profile,"-kept.txt")))
}
print(summary(metadata[,c("nFrags","TSSEnrichment","DoubletEnrichment","DoubletScore")]))
print(getAvailableMatrices(p))
