# Export the public SeuratObject PBMC example for the independent MAGIC comparison.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L, !file.exists(args[1L]))
stopifnot(as.character(packageVersion("SeuratObject")) == "5.4.0")
data("pbmc_small", package = "SeuratObject")
options(digits = 17)
x <- t(as.matrix(SeuratObject::GetAssayData(pbmc_small, assay = "RNA", layer = "data")))
stopifnot(identical(dim(x), c(80L, 230L)))
write.table(data.frame(cell = rownames(x), x, check.names = FALSE), args[1L],
            sep = "\t", quote = FALSE, row.names = FALSE)
