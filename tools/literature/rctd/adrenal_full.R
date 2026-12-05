# Independently fit the original P117 Visium workflow with matched GEO count inputs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Usage: adrenal_full.R OBJECT_DIRECTORY PREPARED_DIRECTORY SECTION NEW_OUTPUT CORES")
section <- match.arg(args[[3L]], c("A1", "B1", "C1", "D1"))
out <- args[[4L]]
cores <- as.integer(args[[5L]])
stopifnot(length(cores) == 1L, !is.na(cores), cores >= 1L)
if (!dir.create(out, recursive = FALSE)) stop("Choose a new result directory")
suppressPackageStartupMessages(library(spacexr))
stopifnot(as.character(packageVersion("spacexr")) == "2.2.1")
ref <- readRDS(file.path(args[[1L]], "Reference.rds"))
puck <- readRDS(file.path(args[[1L]], paste0(section, ".rds")))
set.seed(117L)
fit <- create.RCTD(puck, ref, max_cores = cores)
fit <- run.RCTD(fit, doublet_mode = "full")
saveRDS(fit, file.path(out, "fitted.rds"))
weights <- as.matrix(fit@results$weights)
write.table(weights, file.path(out, "original-weights.tsv"), sep = "\t", quote = FALSE, col.names = NA)
normalized <- as.matrix(spacexr::normalize_weights(weights))
published <- read.delim(file.path(args[[2L]], section, "published-weights.tsv"),
                        row.names = 1L, check.names = FALSE)
stopifnot(!anyDuplicated(rownames(weights)), !anyDuplicated(rownames(published)),
          setequal(colnames(published), colnames(weights)), all(rownames(weights) %in% rownames(published)),
          all(is.finite(weights)), all(weights >= 0))
observed <- as.matrix(published[rownames(weights), colnames(weights), drop = FALSE])
usable <- apply(is.finite(observed), 1L, all)
if (!any(usable)) stop("No complete published weight rows")
complete <- observed[usable, , drop = FALSE]
estimated <- normalized[usable, , drop = FALSE]
delta <- estimated - complete
type_stats <- lapply(colnames(weights), function(label) {
    x <- estimated[, label]
    y <- complete[, label]
    list(cell_type = label, pearson = if (sd(x) > 0 && sd(y) > 0) cor(x, y) else NA_real_,
         mean_absolute_difference = mean(abs(x - y)), median_absolute_difference = median(abs(x - y)))
})
tab <- table(factor(max.col(complete, ties.method = "first"), seq_len(ncol(complete))),
             factor(max.col(estimated, ties.method = "first"), seq_len(ncol(estimated))))
receipt <- list(section = section, version = as.character(packageVersion("spacexr")),
                mode = "full", seed = 117L, cores = cores, input_spots = nrow(published),
                upstream_fitted_spots = nrow(weights), compared_spots = sum(usable),
                published_input_spots_without_fit = length(setdiff(rownames(published), rownames(weights))),
                published_nonfinite_among_fits = sum(!usable),
                published_weight_sum_range = range(rowSums(complete)),
                normalized_weight_sum_range = range(rowSums(estimated)),
                n_cell_types = ncol(weights), weights_compared = length(delta),
                mean_absolute_difference = mean(abs(delta)), largest_absolute_difference = max(abs(delta)),
                matching_top_cell_type = sum(diag(tab)), per_type = type_stats,
                inputs = "Uncorrected GEO raw counts matched to author-published barcodes and annotations.",
                comparison = "Package-native normalized proportions against public H5AD columns; the 11 single-cell GEO matrices have higher molecular counts than the published reference metadata.")
jsonlite::write_json(receipt, file.path(out, "study-comparison.json"), auto_unbox = TRUE, pretty = TRUE,
                     digits = 16, na = "null")
