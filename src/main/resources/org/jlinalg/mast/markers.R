# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
skip <- function(message) {
    cat("SKIP3. ", message, "\n", file = stderr(), sep = "")
    quit(save = "no", status = 3L)
}
for (pkg in c("jsonlite", "Seurat", "SeuratObject", "MAST"))
    if (!requireNamespace(pkg, quietly = TRUE)) skip(paste("Install", pkg, "in the selected R library and retry."))
q <- jsonlite::fromJSON(args[[1]], simplifyVector = FALSE)
out <- args[[2]]
check_version <- function(name, expected) {
    actual <- as.character(utils::packageVersion(name))
    if (!is.null(expected) && !identical(expected, actual))
        skip(sprintf("Requested %s %s, found %s. Select a compatible --rscript and retry.", name, expected, actual))
    actual
}
seurat_version <- check_version("Seurat", q$expected_seurat)
mast_version <- check_version("MAST", q$expected_version)
object <- readRDS(q$object)
if (!inherits(object, "Seurat")) stop("Supply a prepared Seurat RDS object.")
if (!is.null(q$assay)) {
    if (!(q$assay %in% names(object@assays))) stop("Requested assay is absent from the Seurat object.")
    SeuratObject::DefaultAssay(object) <- q$assay
}
latent <- unlist(q$latent, use.names = FALSE)
if (!all(c(latent, q$group_by) %in% colnames(object[[]])))
    stop("Check the grouping and latent-variable names against the object metadata.")
params <- list(object = object, ident.1 = q$ident_1, test.use = "MAST", verbose = FALSE)
if (!is.null(q$ident_2)) params$ident.2 <- q$ident_2
if (!is.null(q$group_by)) params$group.by <- q$group_by
if (length(latent)) params$latent.vars <- latent
if (!is.null(q$slot)) params$slot <- q$slot
if (!is.null(q$logfc_threshold)) params$logfc.threshold <- as.numeric(q$logfc_threshold)
if (!is.null(q$min_pct)) params$min.pct <- q$min_pct
if (!is.null(q$only_positive)) params$only.pos <- q$only_positive
observed_warnings <- character()
result <- withCallingHandlers(do.call(Seurat::FindMarkers, params), warning = function(w) {
    observed_warnings <<- unique(c(observed_warnings, conditionMessage(w)))
    invokeRestart("muffleWarning")
})
result <- data.frame(feature = rownames(result), result, check.names = FALSE, row.names = NULL)
for (column in names(result)) if (is.numeric(result[[column]])) {
    x <- result[[column]]
    result[[column]] <- sprintf("%.17g", x)
    result[[column]][is.na(x) & !is.nan(x)] <- NA_character_
}
utils::write.table(result, file.path(out, "markers.tsv"), sep = "\t", quote = TRUE,
                   qmethod = "double", row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
runtime <- list(seurat_version = seurat_version, mast_version = mast_version,
                r_version = as.character(getRversion()), assay = SeuratObject::DefaultAssay(object),
                object_cells = ncol(object), returned = nrow(result), result_fields = names(result),
                warnings = as.list(observed_warnings))
jsonlite::write_json(runtime, file.path(out, "runtime.json"), auto_unbox = TRUE, pretty = TRUE)
