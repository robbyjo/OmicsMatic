# SPDX-License-Identifier: GPL-3.0-or-later
# The original v1.1.5 function is internal to the installed scDist namespace.
run_comparison <- function(spec, outdir) {
  if (!requireNamespace("tidyverse", quietly = TRUE)) {
    scdist_skip("Install tidyverse in the R library used by scDist and rerun compare-original in a new output directory.")
  }
  compare <- getFromNamespace("condition_v_celltype_distance", "scDist")
  result <- do.call(compare, spec$args)
  distances <- result$D
  stopifnot(is.matrix(distances), is.numeric(distances), nrow(distances) == ncol(distances))
  n <- nrow(distances)
  labels <- rownames(distances)
  if (is.null(labels) && n > 0L) {
    labels <- as.character(seq_len(n))
    warning("The original function returned unnamed matrix axes. The output uses their one-based positions; consult comparison.rds before assigning a cell type.")
  }
  if (!is.null(colnames(distances)) && !identical(colnames(distances), labels)) {
    stop("The original function returned different row and column labels. Inspect the upstream run.")
  }
  if (!isTRUE(all.equal(unname(distances), unname(t(distances)), tolerance = 0))) {
    stop("The original function returned an asymmetric distance matrix.")
  }
  # The last column supplied to reshape2::melt is the condition estimate. Its
  # values are stored in the point layer, even when a cluster is named "condition".
  condition_layer <- result$plot$layers[[3L]]$data
  stopifnot(all(c("Var1", "Var2", "value") %in% names(condition_layer)), nrow(condition_layer) >= n)
  estimates <- tail(condition_layer, n)
  stopifnot(all(as.character(estimates$Var2) == "condition"))
  if (n == 0L) {
    labels <- character()
    warning("scDist returned no eligible cell types. Check cell counts and the sampled levels of every effect.")
  }
  if (n == 1L) {
    warning("Only one cell type was returned. No between-cell-type contrast is available.")
  }
  if (any(!is.finite(estimates$value))) {
    warning("A source condition distance is nonfinite. Inspect the original fit and its sampled design.")
  }
  write_tsv <- function(x, name) {
    utils::write.table(x, file = file.path(outdir, name), sep = "\t", quote = FALSE,
                       row.names = FALSE, col.names = TRUE, na = "NA")
  }
  num <- function(x) {
    out <- sprintf("%.17g", x)
    out[is.na(x) & !is.nan(x)] <- "NA"
    out
  }
  matrix_rows <- expand.grid(column = seq_len(n), row = seq_len(n))
  values <- distances[cbind(matrix_rows$row, matrix_rows$column)]
  write_tsv(data.frame(cluster_a = labels[matrix_rows$row], cluster_b = labels[matrix_rows$column],
                       distance = num(values)), "cell-type-distances.tsv")
  write_tsv(data.frame(cluster = labels, source_plot_label = as.character(estimates$Var1),
                       distance = num(estimates$value)), "condition-distances.tsv")
  lower <- which(lower.tri(distances), arr.ind = TRUE)
  values <- distances[lower]
  state <- rep("estimated", length(values))
  state[which(values == 0)] <- "zero_or_failed_source_fit"
  state[!is.finite(values)] <- "nonfinite_source_fit"
  if (any(state == "zero_or_failed_source_fit")) {
    warning("A between-type distance is exactly zero. The original function also leaves zero after a caught pairwise fit error. Inspect the original log before using those rows.")
  }
  if (any(state == "nonfinite_source_fit")) {
    warning("A between-type distance is nonfinite. Check the original log for the affected pair.")
  }
  if (length(intersect(labels, "condition"))) {
    warning("A cell type is named 'condition'. The source plot uses that label for condition estimates and excludes it from its between-type points. The matrix retains it.")
  }
  plotted <- !is.na(values) & values > 1e-10 &
             labels[lower[, 1L]] != "condition" & labels[lower[, 2L]] != "condition"
  write_tsv(data.frame(cluster_a = labels[lower[, 1L]], cluster_b = labels[lower[, 2L]],
                       distance = num(values), status = state, in_source_boxplot = plotted),
            "comparison-status.tsv")
  saveRDS(result, file.path(outdir, "comparison.rds"))
  invisible(NULL)
}
