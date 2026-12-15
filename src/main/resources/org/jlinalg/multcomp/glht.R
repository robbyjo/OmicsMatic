# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply the request JSON and an output directory.")
unavailable <- function(message) {
    cat(message, "\n", file = stderr())
    quit(status = 3L)
}
for (pkg in c("jsonlite", "multcomp")) {
    if (!requireNamespace(pkg, quietly = TRUE)) unavailable(paste("Install R package", pkg))
}
q <- jsonlite::fromJSON(args[[1L]], simplifyVector = FALSE)
out <- args[[2L]]
version <- as.character(utils::packageDescription("multcomp")$Version)
if (!is.null(q$expected_version) && package_version(version) != package_version(q$expected_version)) {
    unavailable(sprintf("Requested multcomp %s, found %s. Supply an Rscript with the requested package.", q$expected_version, version))
}
read_table <- function(path, required) {
    x <- utils::read.delim(path, colClasses = "character", check.names = FALSE, na.strings = NULL,
                           fill = FALSE, blank.lines.skip = FALSE, comment.char = "", fileEncoding = "UTF-8")
    if (!nrow(x) || anyDuplicated(names(x)) || any(!nzchar(names(x))) || !all(required %in% names(x))) {
        stop("Supply a nonempty table with unique headers including ", paste(required, collapse = ", "))
    }
    x
}
numbers <- function(x, field) {
    v <- suppressWarnings(as.numeric(x))
    if (any(!is.finite(v))) stop("Supply finite numerical values for ", field)
    v
}
dunnett <- function(q) {
    d <- read_table(q$input, c(q$response, q$group))
    y <- d[[q$response]]
    g <- d[[q$group]]
    missing <- trimws(y) %in% c("", ".", "NA") | trimws(g) %in% c("", ".", "NA")
    if (any(missing)) warning(sprintf("Omitted %d rows with a missing response or group.", sum(missing)))
    z <- data.frame(response = numbers(y[!missing], q$response), group = factor(g[!missing]))
    if (nlevels(z$group) < 2L || !q$control %in% levels(z$group)) stop("Supply an observed control and at least one comparison group.")
    z$group <- stats::relevel(z$group, ref = q$control)
    fit <- stats::lm(response ~ group, data = z, contrasts = list(group = "contr.treatment"))
    if (stats::df.residual(fit) <= 0L) stop("The one-way model needs residual degrees of freedom.")
    list(test = multcomp::glht(fit, linfct = multcomp::mcp(group = "Dunnett")),
         details = list(n_input = nrow(d), n_used = nrow(z), n_omitted = sum(missing),
                        control = q$control, group_counts = as.list(table(z$group))))
}
from_tables <- function(q) {
    a <- read_table(q$coefficients, c("term", "estimate"))
    terms <- a$term
    if (any(!nzchar(trimws(terms))) || anyDuplicated(terms)) stop("Use distinct nonblank coefficient terms.")
    beta <- stats::setNames(numbers(a$estimate, "estimate"), terms)
    cov <- read_table(q$covariance, c("row", "column", "covariance"))
    ij <- cbind(match(cov$row, terms), match(cov$column, terms))
    if (anyNA(ij) || anyDuplicated(data.frame(ij)) || nrow(ij) != length(terms)^2) {
        stop("Supply one covariance for every ordered pair of fitted terms.")
    }
    sigma <- matrix(0, length(terms), length(terms), dimnames = list(terms, terms))
    sigma[ij] <- numbers(cov$covariance, "covariance")
    if (!isSymmetric(sigma)) stop("Supply a symmetric covariance matrix.")
    values <- eigen(sigma, symmetric = TRUE, only.values = TRUE)$values
    if (min(values) < -sqrt(.Machine$double.eps) * max(abs(values))) stop("The supplied covariance is not positive semidefinite.")
    hypotheses <- read_table(q$contrasts, c("contrast", "term", "weight"))
    labels <- unique(hypotheses$contrast)
    if (any(!nzchar(trimws(labels))) || anyDuplicated(hypotheses[c("contrast", "term")]) || !all(hypotheses$term %in% terms)) {
        stop("Give each contrast a name and use each fitted coefficient term at most once in it.")
    }
    weights <- matrix(0, length(labels), length(terms), dimnames = list(labels, terms))
    weights[cbind(match(hypotheses$contrast, labels), match(hypotheses$term, terms))] <- numbers(hypotheses$weight, "weight")
    if (any(rowSums(abs(weights)) == 0)) stop("Each contrast requires at least one nonzero weight.")
    fit <- multcomp::parm(beta, sigma, df = q$df)
    list(test = multcomp::glht(fit, linfct = weights), details = list(coefficient_terms = as.list(terms)))
}
run <- function() {
    warnings <- character()
    withCallingHandlers({
        prepared <- switch(q$operation, dunnett = dunnett(q), glht = from_tables(q), stop("Unknown multcomp operation."))
        fit <- prepared$test
        se <- sqrt(diag(stats::vcov(fit)))
        if (any(!is.finite(se)) || any(se <= 0)) stop("Each requested contrast must have positive finite variance.")
        set.seed(q$seed)
        result <- summary(fit, test = multcomp::adjusted("single-step"))$test
        intervals <- stats::confint(fit, level = q$confidence)$confint
        tab <- data.frame(contrast = rownames(intervals), estimate = unname(stats::coef(fit)),
                          std_error = unname(se), statistic = unname(result$tstat),
                          p_value = as.numeric(result$pvalues), lower = intervals[, "lwr"], upper = intervals[, "upr"])
        utils::write.table(tab, file.path(out, "comparisons.tsv"), sep = "\t", row.names = FALSE,
                           quote = 1L, qmethod = "double", na = "NA")
        versions <- lapply(c("multcomp", "mvtnorm", "TH.data", "sandwich"), function(p) as.character(utils::packageDescription(p)$Version))
        names(versions) <- c("multcomp", "mvtnorm", "TH.data", "sandwich")
        info <- c(list(operation = q$operation, multcomp_version = version, input_sha256 = q$input_sha256,
                       n_contrasts = nrow(tab), df = fit$df, seed = q$seed, confidence = q$confidence,
                       adjustment = "single-step", alternative = "two.sided", packages = versions,
                       integration_error = attr(result$pvalues, "error"), r_version = R.version.string),
                  prepared$details)
        info$warnings <- as.list(unique(warnings))
        jsonlite::write_json(info, file.path(out, "runtime.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE)
    }, warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
}
tryCatch(run(), error = function(e) {
    cat(conditionMessage(e), "\n", file = stderr())
    quit(status = 2L)
})
