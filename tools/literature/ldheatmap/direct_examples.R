# Use the release's original "genotype" columns and map objects for the reference.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1]), !file.exists(args[2]))
dir.create(args[2], mode = "0700")
options(digits = 17)
suppressPackageStartupMessages(library(LDheatmap))
for (group in c("CEU","CHBJPT")) {
    source <- new.env()
    for (suffix in c("SNP","Dist")) load(file.path(args[1], paste0(group, suffix, ".rda")), envir = source)
    g <- get(paste0(group,"SNP"), envir = source)
    pos <- get(paste0(group,"Dist"), envir = source)
    for (measure in c("r2", "dprime")) {
        stem <- file.path(args[2], paste0(group,"-",measure))
        grDevices::pdf(paste0(stem,".pdf"), width = 8, height = 8, useDingbats = FALSE)
        val <- tryCatch(LDheatmap::LDheatmap(g, genetic.distances = pos,
                  LDmeasure = if (measure == "r2") "r" else "D'"), finally = grDevices::dev.off())
        m <- val$LDmatrix
        write.table(data.frame(marker = rownames(m), m, check.names = FALSE), paste0(stem,"-matrix.tsv"),
                    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
        colors <- matrix(val$LDheatmapGrob$children$heatMap$children$heatmap$gp$fill,
                         nrow = nrow(m), dimnames = dimnames(m))
        write.table(data.frame(marker = rownames(m), colors, check.names = FALSE), paste0(stem,"-colors.tsv"),
                    sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
    }
}
