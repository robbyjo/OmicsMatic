# Compare independently invoked original functions with the packaged CLI and its TSVs.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, !file.exists(args[3]))
suppressPackageStartupMessages(library(admixtools))
methods <- c("f2", "qpadm", "qpwave", "qpgraph", "find-graphs", "compare-graphs")
numeric_count <- structure_count <- table_cells <- max_error <- 0
same <- function(a, b) stopifnot(identical(a, b))

check <- function(a, b) {
  if (inherits(a, "igraph")) {
    same(igraph::as_edgelist(a, names = TRUE), igraph::as_edgelist(b, names = TRUE))
    same(igraph::is_directed(a), igraph::is_directed(b))
    structure_count <<- structure_count + 1
  } else if (is.list(a)) {
    same(length(a), length(b))
    same(names(a), names(b))
    if (is.data.frame(a)) same(nrow(a), nrow(b))
    for (i in seq_along(a)) check(a[[i]], b[[i]])
  } else if (is.numeric(a)) {
    stopifnot(is.numeric(b))
    same(dim(a), dim(b))
    same(dimnames(a), dimnames(b))
    same(length(a), length(b))
    same(is.na(a), is.na(b))
    same(is.nan(a), is.nan(b))
    same(is.infinite(a), is.infinite(b))
    same(as.numeric(a[is.infinite(a)]), as.numeric(b[is.infinite(b)]))
    keep <- is.finite(a)
    err <- if (any(keep)) max(abs(a[keep] - b[keep])) else 0
    max_error <<- max(max_error, err)
    numeric_count <<- numeric_count + length(a)
    stopifnot(err < 1e-8)
  } else {
    same(a, b)
  }
}

tab <- function(dir, name, expected) {
  if (is.null(expected)) return()
  x <- read.delim(file.path(dir, paste0(name, ".tsv")), check.names = FALSE,
                  colClasses = "character", na.strings = character(), quote = "", comment.char = "")
  expected <- as.data.frame(expected, optional = TRUE)
  same(names(x), names(expected))
  same(nrow(x), nrow(expected))
  for (n in names(x)) {
    value <- expected[[n]]
    if (is.numeric(value)) {
      parsed <- suppressWarnings(as.numeric(x[[n]]))
      check(as.numeric(value), parsed)
      stopifnot(all(x[[n]][is.na(value) & !is.nan(value)] == "NA"),
                all(x[[n]][is.nan(value)] == "NaN"))
    } else {
      target <- as.character(value)
      target[is.na(target)] <- "NA"
      same(target, x[[n]])
    }
  }
  table_cells <<- table_cells + nrow(x) * ncol(x)
}

cases <- list()
for (method in methods) {
  numeric_count <- structure_count <- table_cells <- max_error <- 0
  dir <- file.path(args[2], method)
  original <- readRDS(file.path(args[1], method, "result.rds"))
  output <- readRDS(file.path(dir, if (method == "f2") "f2-blocks.rds" else "result.rds"))
  if (method == "compare-graphs") original <- original[c("comparison", "fits")]
  check(original, output)
  detail <- list()
  if (method == "f2") {
    labels <- dimnames(original)
    tab(dir, "populations", data.frame(index = seq_along(labels[[1]]), population = labels[[1]]))
    tab(dir, "blocks", data.frame(index = seq_along(labels[[3]]), block = labels[[3]]))
    detail <- list(populations = dim(original)[1], blocks = dim(original)[3],
                   block_array_values = length(original), represented_marker_count = sum(as.numeric(sub("^l", "", labels[[3]]))))
  } else if (method %in% c("qpadm", "qpwave")) {
    for (n in names(original)) if (!is.null(original[[n]])) tab(dir, n, original[[n]])
    detail <- list(rank_rows = nrow(original$rankdrop))
    if (method == "qpadm") {
      detail$weights <- as.data.frame(original$weights)
      detail$nested_models <- nrow(original$popdrop)
    }
  } else if (method == "qpgraph") {
    for (n in intersect(names(original), c("edges", "f3", "f4", "f2", "opt"))) tab(dir, n, original[[n]])
    score <- data.frame(score = original$score)
    if (!is.null(original$worst_residual)) score$worst_residual <- original$worst_residual
    tab(dir, "score", score)
    ref <- example_qpgraph_ref_results
    origf <- original$f3
    reff <- ref$f3
    same(origf[, 1:3], reff[, 1:3])
    same(original$edges[, c("from", "to", "type")], ref$edges[, c("from", "to", "type")])
    detail <- list(score = original$score, edges = nrow(original$edges), f3_rows = nrow(origf),
                   f2_rows = nrow(original$f2), f4_rows = nrow(original$f4),
                   stored_score = ref$score, stored_score_abs_difference = abs(ref$score - original$score),
                   max_stored_edge_weight_difference = max(abs(original$edges$weight - ref$edges$weight)),
                   max_stored_observed_f3_difference = max(abs(origf$est - reff$est)),
                   max_stored_fitted_f3_difference = max(abs(origf$fit - reff$fit)),
                   max_stored_f3_SE_difference = max(abs(origf$se - reff$se)),
                   max_residual_difference = max(abs(origf$diff - reff$diff)),
                   max_residual_after_reversing_sign = max(abs(origf$diff + reff$diff)),
                   max_z_difference = max(abs(origf$z - reff$z)),
                   max_z_after_reversing_sign = max(abs(origf$z + reff$z)))
  } else if (method == "find-graphs") {
    modeltabs <- edgetabs <- list()
    for (r in seq_along(original)) {
      g <- original[[r]]
      modeltabs[[r]] <- cbind(replicate = r, model = seq_len(nrow(g)),
                               as.data.frame(g[, setdiff(names(g), c("graph", "edges"))]),
                               constraints_satisfied = TRUE)
      edges <- lapply(seq_len(nrow(g)), function(i) {
        cbind(replicate = r, model = i, as.data.frame(g$edges[[i]]))
      })
      edgetabs[[r]] <- do.call(rbind, edges)
    }
    models <- do.call(rbind, modeltabs)
    tab(dir, "models", models)
    tab(dir, "edges", do.call(rbind, edgetabs))
    best <- models[which.min(models$score), ]
    tab(dir, "best-edges", original[[best$replicate]]$edges[[best$model]])
    check(original[[best$replicate]]$graph[[best$model]], readRDS(file.path(dir, "best-graph.rds")))
    detail <- list(replicates = length(original), candidates_per_replicate = vapply(original, nrow, integer(1)),
                   unique_topology_hashes = length(unique(models$hash)), best_score = best$score,
                   best_replicate = best$replicate, best_model = best$model)
  } else {
    a <- original$fits[[1]]
    b <- original$fits[[2]]
    scores <- data.frame(replicate = a$id, score1 = a$score, score2 = b$score,
                         score_test1 = a$score_test, score_test2 = b$score_test)
    tab(dir, "paired-scores", scores)
    tab(dir, "comparison", as.data.frame(original$comparison))
    delta <- a$score_test - b$score_test
    empirical <- max(1 / length(delta), 2 * min(mean(delta < 0), 1 - mean(delta < 0)))
    stopifnot(abs(empirical - original$comparison$p_emp) < 1e-12)
    detail <- list(paired_bootstrap_replicates = length(delta), original_empirical_p = empirical,
                   paired_out_of_sample_mean_difference = mean(delta),
                   held_out_first_score_lower = sum(delta < 0))
  }
  cases[[method]] <- c(list(raw_and_tsv_numeric_values_compared = numeric_count, tsv_cells = table_cells,
                            graph_topologies_compared = structure_count, maximum_absolute_error = max_error),
                       detail)
}
result <- list(status = "PASS", release = "2.0.0", source_commit = "b9be65b5e62144c94467ac7868b754a6a00b0e68",
               germline_f2_data = list(populations = dim(example_f2_blocks)[1],
                                        blocks = dim(example_f2_blocks)[3],
                                        count_from_length_labels = sum(as.numeric(sub("^l", "", dimnames(example_f2_blocks)[[3]])))),
               cases = cases)
jsonlite::write_json(result, args[3], pretty = TRUE, digits = NA, auto_unbox = TRUE, na = "null")
