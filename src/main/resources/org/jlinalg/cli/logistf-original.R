# SPDX-License-Identifier: GPL-3.0-or-later
# Authored transport for a locally installed, unmodified CRAN logistf.
args <- commandArgs(trailingOnly = TRUE)
unavailable <- function(message) {
    cat(message, "\n", file = stderr())
    quit(status = 3)
}
if (length(args) != 6L) stop("Expected design, terms, output, tested column, null and confidence.")
if (!requireNamespace("logistf", quietly = TRUE))
    unavailable("Install the original R package logistf 1.26.1 and its dependencies in this R library.")
version <- as.character(utils::packageVersion("logistf"))
if (version != "1.26.1")
    unavailable(paste("Found logistf", version, "but this operation requires 1.26.1."))

dat <- utils::read.delim(args[1L], check.names = FALSE, colClasses = "numeric")
terms <- readLines(args[2L], encoding = "UTF-8", warn = FALSE)
out <- args[3L]
tested <- as.integer(args[4L])
null <- as.numeric(args[5L])
want_interval <- args[6L] != "none"
conf <- if (want_interval) as.numeric(args[6L]) else 0.95

# Use only internal numeric column names in R formulas. Return the exact user labels.
predictors <- names(dat)[-(1:2)]
formula <- if (length(predictors)) stats::reformulate(predictors, ".y") else .y ~ 1
if (length(terms) != length(predictors) + 1L || terms[1L] != "(Intercept)" ||
    !tested %in% seq_along(terms) || (!all(is.finite(as.matrix(dat)))) ||
    !identical(sort(unique(dat$.y)), c(0, 1))) stop("Invalid numeric design.")
mx <- stats::model.matrix(formula, dat)
if (qr(mx)$rank != ncol(mx)) stop("The Firth model requires linearly independent design columns.")

notices <- character()
checked <- function(expr) {
    withCallingHandlers(expr, warning = function(w) {
        msg <- conditionMessage(w)
        if (grepl("maximum number of iterations|nonconverg|not converg|iteration limit", msg, ignore.case = TRUE))
            stop(msg, call. = FALSE)
        notices <<- unique(c(notices, msg))
        invokeRestart("muffleWarning")
    })
}
fit <- checked(logistf::logistf(formula, data = dat, offset = .offset, firth = TRUE,
                                flic = FALSE, pl = want_interval, plconf = tested, alpha = 1 - conf))
test <- checked(logistf::logistftest(fit, test = tested, values = null, firth = TRUE))
if (test$df != 1L || length(fit$coefficients) != length(terms) ||
    !all(is.finite(c(fit$coefficients, fit$var, test$loglik, test$prob))))
    stop("The original fit or constrained likelihood returned invalid numerical results.")
full <- unname(test$loglik["full"])
constrained <- unname(test$loglik["null"])
lr <- 2 * (full - constrained)
if (lr < -1e-7 * max(1, abs(full))) stop("Constrained likelihood exceeded the full model likelihood.")
logp <- stats::pchisq(lr, df = 1, lower.tail = FALSE, log.p = TRUE)
write_tsv <- function(table, name) {
    for (key in names(table)) if (is.numeric(table[[key]]))
        table[[key]] <- sprintf("%.17g", table[[key]])
    utils::write.table(table, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE,
                       col.names = TRUE, fileEncoding = "UTF-8")
}
write_tsv(data.frame(term = terms, estimate = fit$coefficients,
                     std_error = sqrt(diag(fit$var))), "coefficients.tsv")
n <- length(terms)
write_tsv(data.frame(term1 = rep(terms, times = n), term2 = rep(terms, each = n),
                     covariance = as.vector(fit$var)), "covariance.tsv")
write_tsv(data.frame(term = terms[tested], null_value = null, penalized_loglik_full = full,
                     penalized_loglik_constrained = constrained, likelihood_ratio = lr,
                     p_value = unname(test$prob), log_p_value = logp), "test.tsv")
if (want_interval) {
    ends <- c(fit$ci.lower[tested], fit$ci.upper[tested])
    if (!all(is.finite(ends)) || ends[1L] > fit$coefficients[tested] ||
        ends[2L] < fit$coefficients[tested]) stop("The original profile bounds do not contain the fitted coefficient.")
    write_tsv(data.frame(term = terms[tested], confidence = conf, lower = ends[1L], upper = ends[2L]), "profile.tsv")
}
write_tsv(data.frame(key = c("package", "version", "R", "rows", "terms", "tested_index", "test_df",
                             "firth", "flic", "profile", "p_value_definition", "log_p_value_definition"),
                     value = c("logistf", version, R.version.string, nrow(dat), n, tested, test$df,
                               TRUE, FALSE, want_interval, "original logistftest prob",
                               "pchisq(likelihood_ratio,1,lower.tail=FALSE,log.p=TRUE)")), "runtime.tsv")
if (length(notices)) writeLines(notices, file.path(out, "original-warnings.txt"), useBytes = TRUE)
