# SPDX-License-Identifier: GPL-3.0-or-later
# Typed adapter to the installed, unmodified glmnet package.
args <- commandArgs(trailingOnly = TRUE)
# R on Windows can start in the C locale when handed a Unix locale name.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
fail <- function(message, status = 2L) {
  prefix <- if (status == 3L) "SKIP3. " else "FAIL2. "
  cat(prefix, gsub("[\r\n]+", " ", message), "\n", sep = "", file = stderr())
  quit(save = "no", status = status, runLast = FALSE)
}
invisible(tryCatch(loadNamespace("glmnet"), error = function(e) {
  fail(paste("Load glmnet and its dependencies with this Rscript, then rerun.",
             "Set R_LIBS_USER to a compatible library.", conditionMessage(e)), 3L)
}))
number <- function(x) sprintf("%.17g", as.numeric(x))
tsv_id <- function(x) {
  quoted <- grepl('"|^[[:space:]]|[[:space:]]$', x)
  x[quoted] <- paste0('"', gsub('"', '""', x[quoted], fixed = TRUE), '"')
  x
}

stability <- function(x, y, family, standardize, intercept, out, write_tsv) {
  seed <- as.integer(args[9])
  repetitions <- as.integer(args[10])
  prior_calls <- if (length(args) == 14L) as.integer(args[12]) else 0L
  stopifnot(!is.na(prior_calls), prior_calls >= 0L)
  alphas <- as.numeric(strsplit(args[11], ",", fixed = TRUE)[[1]])
  if (any(x < 0)) stop("Stability requires a nonnegative count or indicator design for the column-sum filter.")
  if (nrow(x) < 10L) stop("Supply at least ten samples for the original tenfold cross-validation.")
  sums <- colSums(x)
  cutoff <- min(nrow(x) * 0.002, 5)
  retained <- sums >= cutoff
  write_tsv(data.frame(term = tsv_id(colnames(x)), column_sum = number(sums),
                       minimum_sum = number(cutoff), retained = retained), "features.tsv")
  if (sum(retained) < 2L) stop("The original count filter retained fewer than two predictors.")
  x <- Matrix::Matrix(x[, retained, drop = FALSE], sparse = TRUE)
  terms <- colnames(x)
  b <- matrix(0, ncol(x), repetitions)
  tuning <- vector("list", repetitions)
  search <- vector("list", repetitions)
  dev_ratio <- numeric(repetitions)
  repeated <- file(file.path(out, "repeated-coefficients.tsv"), "wt", encoding = "UTF-8")
  on.exit(close(repeated))
  writeLines("repeat\tterm\tcoefficient", repeated)
  set.seed(seed)
  if (prior_calls > 0L) {
    fold_labels <- rep(seq_len(10L), length.out = nrow(x))
    for (j in seq_len(prior_calls)) sample(fold_labels)
  }
  for (i in seq_len(repetitions)) {
    loss <- numeric(length(alphas))
    lambda <- numeric(length(alphas))
    for (j in seq_along(alphas)) {
      # Omitting foldid and lambda gives a new genuine tenfold split and automatic path per candidate.
      fit <- glmnet::cv.glmnet(x, y, alpha = alphas[j], family = family,
                               standardize = standardize, intercept = intercept)
      loss[j] <- min(fit$cvm)
      lambda[j] <- fit$lambda.min
    }
    if (!all(is.finite(loss)) || !all(is.finite(lambda))) stop("Nonfinite original candidate loss or selected lambda.")
    best <- which.min(loss)
    final <- glmnet::glmnet(x, y, alpha = alphas[best], family = family,
                            standardize = standardize, intercept = intercept)
    b[, i] <- as.numeric(stats::coef(final, s = lambda[best])[-1, , drop = FALSE])
    writeLines(paste(i, tsv_id(terms), number(b[, i]), sep = "\t"), repeated)
    search[[i]] <- data.frame("repeat" = i, alpha = number(alphas), lambda_min = number(lambda),
                              min_cvm = number(loss), selected = seq_along(alphas) == best, check.names = FALSE)
    tuning[[i]] <- search[[i]][best, c("repeat", "alpha", "lambda_min", "min_cvm"), drop = FALSE]
    dev_ratio[i] <- final$dev.ratio[which(abs(final$lambda - lambda[best]) < 1e-8)]
    tuning[[i]]$refit_deviance_ratio <- number(dev_ratio[i])
  }
  write_tsv(do.call(rbind, tuning), "tuning.tsv")
  write_tsv(do.call(rbind, search), "alpha-search.tsv")
  nz <- rowSums(b != 0)
  write_tsv(data.frame(term = tsv_id(terms), mean_coefficient = number(rowMeans(b)), nonzero_repeats = nz,
                       repetitions = repetitions, selection_frequency = number(nz / repetitions),
                       selected_every_repeat = nz == repetitions), "stability.tsv")
  c(seed = seed, repetitions = repetitions, candidate_alphas = args[11], minimum_sum = number(cutoff),
    if (prior_calls > 0L) c(prior_cv_calls = prior_calls),
    folds = 10L, retained_features = length(terms), design = class(x)[1], lambda_mode = "automatic",
    random_fold_draws = "independent per candidate in input order", RNG = paste(RNGkind(), collapse = ","))
}

fit <- function() {
  expected <- as.integer(tail(args, 2L))
  stopifnot((args[8] == "fit" && length(args) == 10L) ||
            (args[8] == "stability" && length(args) %in% c(13L, 14L)), !anyNA(expected))
  counts <- withCallingHandlers(
    read.delim(args[1], colClasses = "character", check.names = FALSE, quote = "",
               na.strings = character(), comment.char = "", fileEncoding = "UTF-8"),
    warning = function(w) stop("Could not read the full validated UTF-8 matrix. Use an R runtime with UTF-8 support: ",
                                conditionMessage(w), call. = FALSE))
  if (nrow(counts) != expected[1] || ncol(counts) != expected[2] + 3L)
    stop("R read a different number of samples or predictors than the validated input. Check the R text encoding.")
  out <- args[3]
  family <- args[4]
  x <- as.matrix(counts[, -(1:3), drop = FALSE])
  storage.mode(x) <- "double"
  folds <- as.integer(counts[[2]])
  ids <- counts[[1]]
  terms <- c("(Intercept)", names(counts)[-(1:3)])
  y <- as.numeric(counts[[3]])
  lambda <- scan(args[2], what = numeric(), quiet = TRUE)
  measure <- if (family == "gaussian") "mse" else "deviance"
  opts <- list(x = x, y = y, family = family, foldid = folds, alpha = as.numeric(args[5]),
               standardize = args[6] == "true", intercept = args[7] == "true",
               grouped = TRUE, keep = TRUE, type.measure = measure)
  if (length(lambda)) opts$lambda <- lambda
  warnings <- character()
  report <- function(message) {
    message <- gsub("[\r\n\t]+", " ", message)
    warnings <<- unique(c(warnings, message))
    cat("WARNING. ", message, "\n", file = stderr(), sep = "")
  }
  write_tsv <- function(frame, name) {
    write.table(frame, file.path(out, name), row.names = FALSE, col.names = TRUE,
                sep = "\t", quote = FALSE, fileEncoding = "UTF-8")
  }
  with_warnings <- function(expr) withCallingHandlers(expr, warning = function(w) {
    report(conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  write_runtime <- function(extra) {
    runtime <- c(glmnet = utils::packageDescription("glmnet")$Version, R = R.version.string,
                 Matrix = as.character(utils::packageVersion("Matrix")), operation = args[8],
                 family = family, standardize = args[6], intercept = args[7], extra)
    write_tsv(data.frame(key = names(runtime), value = unname(runtime)), "runtime.tsv")
    if (length(warnings)) writeLines(enc2utf8(warnings), file.path(out, "original-warnings.txt"), useBytes = TRUE)
  }
  if (args[8] == "stability") {
    details <- with_warnings(stability(x, y, family, opts$standardize, opts$intercept, out, write_tsv))
    write_runtime(details)
    return(invisible(NULL))
  }
  model <- with_warnings(do.call(glmnet::cv.glmnet, opts))
  master <- model$glmnet.fit
  grid <- as.numeric(model$lambda)
  index <- match(grid, master$lambda)
  stopifnot(length(grid) > 0L, !anyNA(index),
            identical(as.integer(model$foldid), folds),
            nrow(model$fit.preval) == length(ids), ncol(master$beta) == length(master$lambda),
            ncol(model$fit.preval) == length(master$lambda), nrow(master$beta) == ncol(x),
            all(is.finite(model$cvm)), all(is.finite(model$cvsd)),
            all(c(model$lambda.min, model$lambda.1se) %in% grid))
  if (length(lambda) && (length(grid) != length(lambda) ||
      any(abs(grid - lambda) > 32 * .Machine$double.eps * pmax(abs(lambda), .Machine$double.xmin))))
    report("The returned CV path differs from the requested grid. The tables contain only genuine returned path points.")
  if (anyNA(model$fit.preval[, index, drop = FALSE]))
    report("Some original held-out predictions are missing. Their cells are retained as NA.")
  write_tsv(data.frame(lambda = number(grid), cvm = number(model$cvm),
                       cvsd = number(model$cvsd), nzero = as.integer(model$nzero)), "path.tsv")
  write_tsv(data.frame(rule = c("lambda.min", "lambda.1se"),
                       lambda = number(c(model$lambda.min, model$lambda.1se))), "selection.tsv")

  coefs <- file(file.path(out, "coefficients.tsv"), "wt", encoding = "UTF-8")
  on.exit(close(coefs), add = TRUE)
  predictions <- file(file.path(out, "predictions.tsv"), "wt", encoding = "UTF-8")
  on.exit(close(predictions), add = TRUE)
  writeLines("lambda\tterm\tcoefficient", coefs)
  writeLines("sample_id\tfold\tlambda\tprediction", predictions)
  for (i in seq_along(grid)) {
    j <- index[i]
    current <- number(grid[i])
    beta <- c(master$a0[j], as.numeric(master$beta[, j]))
    writeLines(paste(current, tsv_id(terms), number(beta), sep = "\t"), coefs)
    eta <- model$fit.preval[, j]
    prediction <- if (family == "binomial") plogis(eta) else eta
    writeLines(paste(tsv_id(ids), folds, current, number(prediction), sep = "\t"), predictions)
  }
  write_runtime(c(alpha = args[5], measure = measure, grouped_requested = "TRUE", alignment = "lambda",
                  lambda_mode = if (length(lambda)) "explicit" else "automatic",
                  folds = max(folds), returned_path_points = length(grid)))
}
tryCatch(fit(), error = function(e) fail(conditionMessage(e)))
