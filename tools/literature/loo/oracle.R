#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# R051, scaled UKB height estimates and retained posterior draws only.
# Rscript oracle.R HEIGHT_TSV DRAWS_TSV NEW_OUTPUT_DIR
# Prior codes: 1 = Uniform(0,1), 2 = IG(1,1), 3 = IG(0.001,0.001).

read_input <- function(path, fields, types) {
  x <- read.delim(path, colClasses = types, quote = "", comment.char = "",
                  check.names = FALSE, row.names = NULL, fill = FALSE,
                  na.strings = character())
  if (!identical(names(x), fields) || nrow(x) == 0L)
    stop("Expected nonempty TSV with columns ", paste(fields, collapse = ", "), " in ", path)
  if (anyNA(x) || !all(vapply(x, function(a) !is.numeric(a) || all(is.finite(a)), logical(1))))
    stop("Missing or nonfinite value in ", path)
  x
}

# Direct bivariate normal with covariance diag(se^2) + sigma2 * v v'.
# Expand the determinant and adjugate quadratic as sums of nonnegative terms
# to avoid subtracting nearly equal products in almost rank-one components.
log_density <- function(row, sigma2, log_pi) {
  x <- row$female_beta
  y <- row$male_beta
  f <- row$female_se^2
  m <- row$male_se^2
  component <- function(a, b) {
    det <- f*m + sigma2 * (a*a*m + b*b*f)
    num <- x*x*m + y*y*f + sigma2 * (b*x - a*y)^2
    -log(2*pi) - 0.5 * (log(det) + num/det)
  }
  # Null, female-biased, equal, male-biased. The study fixes alpha = sqrt(2).
  lp <- cbind(component(0, 0), component(sqrt(2), 1),
              component(1, 1), component(1, sqrt(2)))
  matrixStats::rowLogSumExps(lp + log_pi)
}

evaluate_prior <- function(height, draws, block_size = 64L) {
  draws <- draws[order(draws$chain, draws$draw), ]
  counts <- table(draws$chain)
  if (anyDuplicated(draws[c("chain", "draw")]) || min(counts) < 4L ||
      length(unique(counts)) != 1L)
    stop("Provide equally long chains with at least four distinct retained draws per chain")
  chain_id <- match(draws$chain, unique(draws$chain))
  log_pi <- log(as.matrix(draws[paste0("pi", 0:3)]))
  n <- nrow(height)
  starts <- seq.int(1L, n, by = block_size)
  blocks <- vector("list", length(starts))
  for (j in seq_along(starts)) {
    ix <- seq.int(starts[j], min(n, starts[j] + block_size - 1L))
    ll <- vapply(ix, function(i) log_density(height[i, ], draws$sigma2, log_pi),
                 numeric(nrow(draws)))
    if (!all(is.finite(ll))) stop("Nonfinite likelihood in height block starting at ", starts[j])
    # Positive rescaling per observation preserves ESS, PSIS weights, p_loo
    # and MCSE. Restore the offsets before combining pointwise estimates.
    offset <- matrixStats::colMaxs(ll)
    ll <- sweep(ll, 2L, offset, "-")
    eff <- loo::relative_eff(exp(ll), chain_id = chain_id, cores = 1L)
    bad <- which(!is.finite(eff) | eff <= 0)
    if (length(bad))
      stop("Undefined relative efficiency at ", height$id[ix[bad[1L]]],
           ". Check for constant likelihoods or insufficient chain length.")
    fit <- loo::loo(ll, r_eff = eff, cores = 1L, save_psis = TRUE)
    pw <- fit$pointwise
    pw[, "elpd_loo"] <- pw[, "elpd_loo"] + offset
    pw[, "looic"] <- -2 * pw[, "elpd_loo"]
    blocks[[j]] <- list(pointwise = pw, diagnostics = fit$diagnostics,
                        tail = attr(fit$psis_object, "tail_len"))
    rm(fit)
  }
  # Reuse the pinned package's constructor for the full-data SEs. In
  # particular, SEs cannot be recovered by adding within-block variances.
  pw <- do.call(rbind, lapply(blocks, "[[", "pointwise"))
  diagnostics <- list()
  for (key in names(blocks[[1L]]$diagnostics))
    diagnostics[[key]] <- unlist(lapply(blocks, function(b) b$diagnostics[[key]]),
                                 use.names = FALSE)
  fit <- loo:::importance_sampling_loo_object(pw, diagnostics, c(nrow(draws), n), "psis")
  tail <- unlist(lapply(blocks, "[[", "tail"), use.names = FALSE)
  stopifnot(length(tail) == n, length(diagnostics$r_eff) == n)
  pt <- data.frame(prior = draws$prior[1L], id = height$id, r_eff = diagnostics$r_eff,
                   pw[, c("elpd_loo", "mcse_elpd_loo", "p_loo", "looic"), drop = FALSE],
                   pareto_k = diagnostics$pareto_k, n_eff = diagnostics$n_eff,
                   tail_len = tail, row.names = NULL)
  list(fit = fit, points = pt)
}

write_tsv <- function(x, path) {
  for (k in names(x)) if (is.double(x[[k]])) x[[k]] <- sprintf("%.17g", x[[k]])
  write.table(x, file = path, sep = "\t", row.names = FALSE, quote = FALSE)
}

main <- function(args) {
  if (length(args) != 3L)
    stop("Usage: Rscript oracle.R HEIGHT_TSV DRAWS_TSV NEW_OUTPUT_DIR")
  if (as.character(packageVersion("loo")) != "2.10.1")
    stop("Install loo 2.10.1 and point R_LIBS to its library")
  out <- args[3L]
  if (file.exists(out)) stop("Choose a new output directory")
  h <- read_input(args[1L], c("id", "female_beta", "female_se", "male_beta", "male_se"),
                  c("character", rep("numeric", 4L)))
  if (nrow(h) < 2L || any(!nzchar(trimws(h$id))) || anyDuplicated(h$id) ||
      any(h$female_se <= 0 | h$male_se <= 0))
    stop("Provide at least two observations, unique nonempty IDs and positive standard errors")
  d <- read_input(args[2L], c("prior", "chain", "draw", paste0("pi", 0:3), "sigma2"),
                  c(rep("integer", 3L), rep("numeric", 5L)))
  weights <- as.matrix(d[paste0("pi", 0:3)])
  if (!setequal(d$prior, 1:3) || any(d$chain < 1L | d$draw < 1L) ||
      any(weights < 0 | weights > 1) || any(abs(rowSums(weights) - 1) > 1e-10) ||
      any(d$sigma2 <= 0 | (d$prior == 1L & d$sigma2 > 1)))
    stop("Check priors 1-3, positive chain and draw numbers, mixture weights and variances")
  results <- lapply(split(d, d$prior), function(x) evaluate_prior(h, x))
  fits <- lapply(results, "[[", "fit")
  points <- do.call(rbind, lapply(results, "[[", "points"))
  comparison <- as.data.frame(loo::loo_compare(fits))
  comparison$prior <- as.integer(comparison$model)
  summary <- comparison[order(comparison$prior), c("prior", "elpd_loo", "se_elpd_loo",
                                                   "p_loo", "se_p_loo", "looic", "se_looic")]
  comparison <- comparison[c("prior", "elpd_diff", "se_diff", "p_worse", "diag_diff", "diag_elpd")]
  if (!dir.create(out, recursive = TRUE)) stop("Cannot create output directory ", out)
  write_tsv(points, file.path(out, "pointwise.tsv"))
  write_tsv(summary, file.path(out, "summary.tsv"))
  write_tsv(comparison, file.path(out, "comparison.tsv"))
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
