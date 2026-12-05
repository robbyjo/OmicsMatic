# Fit the two original RCTD modes to the complete cerebellum example.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !args[1L] %in% c("full", "doublet")) {
    stop("Usage: Rscript check_runtime.R full|doublet output-directory")
}
mode <- args[1L]
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(spacexr))
stopifnot(as.character(packageVersion("spacexr")) == "2.2.1")

read_counts <- function(path) {
    tab <- read.csv(path)
    rownames(tab) <- tab[, 1L]
    tab[, -1L, drop = FALSE]
}
ref_dir <- system.file("extdata", "Reference/Vignette", package = "spacexr", mustWork = TRUE)
spatial_dir <- system.file("extdata", "SpatialRNA/Vignette", package = "spacexr", mustWork = TRUE)
files <- c(reference_counts = file.path(ref_dir, "dge.csv"),
           reference_metadata = file.path(ref_dir, "meta_data.csv"),
           spatial_counts = file.path(spatial_dir, "MappedDGEForR.csv"),
           coordinates = file.path(spatial_dir, "BeadLocationsForR.csv"))
metadata <- read.csv(files[["reference_metadata"]])
cell_types <- as.factor(setNames(metadata$cluster, metadata$barcode))
ref <- Reference(read_counts(files[["reference_counts"]]), cell_types, setNames(metadata$nUMI, metadata$barcode))
counts <- read_counts(files[["spatial_counts"]])
coords <- read.csv(files[["coordinates"]])
rownames(coords) <- coords$barcodes
coords$barcodes <- NULL
puck <- SpatialRNA(coords, counts, colSums(counts))
set.seed(117)
fit <- create.RCTD(puck, ref, max_cores = 1)
fit <- run.RCTD(fit, doublet_mode = mode)
weights <- as.matrix(fit@results$weights)
stopifnot(nrow(weights) > 0L, ncol(weights) == nlevels(cell_types),
          identical(rownames(weights), colnames(fit@spatialRNA@counts)),
          all(is.finite(weights)), all(weights >= 0), sum(weights) > 0)
write.table(weights, file.path(out, "weights.tsv"), sep = "\t", quote = FALSE, col.names = NA)
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
receipt <- list(dataset = "Original cerebellum snRNA-seq and Slide-seq example",
                mode = mode, version = as.character(packageVersion("spacexr")),
                R = R.version.string, rng_kind = RNGkind(), seed = 117L, max_cores = 1L,
                input_sha256 = as.list(vapply(files, sha, character(1))),
                reference_genes = nrow(ref@counts), reference_cells = ncol(ref@counts),
                input_genes = nrow(puck@counts), input_spots = ncol(puck@counts),
                cell_types = colnames(weights), fitted_spots = nrow(weights),
                raw_weight_range = range(weights), raw_row_sum_range = range(rowSums(weights)),
                positive_weights = sum(weights > 0))
if (mode == "doublet") {
    classes <- fit@results$results_df
    pairs <- as.matrix(fit@results$weights_doublet)
    stopifnot(identical(rownames(weights), rownames(classes)), identical(rownames(weights), rownames(pairs)),
              ncol(pairs) == 2L, all(is.finite(pairs)), all(pairs >= 0), !anyNA(classes$spot_class))
    write.table(classes, file.path(out, "classifications.tsv"), sep = "\t", quote = FALSE, col.names = NA)
    write.table(pairs, file.path(out, "two-type-weights.tsv"), sep = "\t", quote = FALSE, col.names = NA)
    receipt$spot_classes <- as.list(table(classes$spot_class))
}
products <- list.files(out, pattern = "[.]tsv$")
receipt$output_sha256 <- as.list(setNames(vapply(file.path(out, products), sha, character(1)), products))
jsonlite::write_json(receipt, file.path(out, "comparison.json"), pretty = TRUE, auto_unbox = TRUE, digits = 16)
