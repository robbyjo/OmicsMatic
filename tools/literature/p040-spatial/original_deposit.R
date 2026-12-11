# Extract the paper's columns independently of the original package replay.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2, !file.exists(args[[2]]))
suppressPackageStartupMessages(library(SpatialExperiment))
spe <- readRDS(args[[1]])
spe <- spe[, as.character(spe$ID) %in% c("P007_9","P016_8")]
fields <- c("Distance_to_DC","Distance_to_CD8","CD8_DC_dyad",
            "Distance_to_DC_CD8_dyad","Distance_to_CD8_DC_dyad_binned")
stopifnot(ncol(spe) == 5860, all(fields %in% names(colData(spe))))
out <- data.frame(cell_id = colnames(spe), as.data.frame(colData(spe)[,fields]))
options(digits = 17)
write.table(out, args[[2]], sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
