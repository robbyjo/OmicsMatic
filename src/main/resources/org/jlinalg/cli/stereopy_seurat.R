# Run the pinned upstream executable script, then reopen its RDS to verify the spatial object.
args <- commandArgs(trailingOnly = TRUE)
packages <- c("Seurat", "SeuratObject", "SeuratDisk", "argparser", "dplyr", "rjson", "ggplot2", "hdf5r", "rhdf5", "stringr", "jsonlite")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    message("SKIPPED. Install missing R packages: ", paste(missing, collapse = ", "))
    quit(status = 3L)
}
versions <- vapply(packages, function(p) as.character(utils::packageVersion(p)), character(1))
if (!startsWith(versions[["Seurat"]], "4.") || !startsWith(versions[["SeuratObject"]], "4.")) {
    message("SKIPPED. Select a compatible Seurat 4 and SeuratObject 4 installation for the original converter.")
    quit(status = 3L)
}
output <- file.path(args[3], "section.rds")
status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(args[1]), "--infile",
                  shQuote(args[2]), "--outfile", shQuote(output)))
if (status != 0L) {
    message("ERROR. The original converter exited with status ", status, ". See its preceding R error.")
    quit(status = 2L)
}
obj <- readRDS(output)
if (!inherits(obj, "Seurat") || !"Spatial" %in% names(obj@assays))
    stop("The RDS does not contain the expected Spatial assay")
counts <- SeuratObject::GetAssayData(obj, assay = "Spatial", slot = "counts")
if (!nrow(counts) || !ncol(counts) || !identical(colnames(counts), rownames(obj@meta.data)))
    stop("The count matrix or cell metadata is incomplete")
report <- list(r_version = as.character(getRversion()), package_versions = as.list(versions),
               genes = nrow(counts), observations = ncol(counts), nonzeros = Matrix::nnzero(counts),
               count_sum = as.numeric(sum(counts)), assay = "Spatial", images = unname(as.list(names(obj@images))))
jsonlite::write_json(report, file.path(args[3], "runtime.json"), auto_unbox = TRUE, pretty = TRUE)
