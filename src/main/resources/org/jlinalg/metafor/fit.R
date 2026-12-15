# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
skip <- function(text) { message(text); quit(status = 3L) }
for (pkg in c("jsonlite", "metafor")) {
    if (!requireNamespace(pkg, quietly = TRUE))
        skip(paste("Install", pkg, "in the selected Rscript library and retry."))
}
q <- jsonlite::fromJSON(args[1])
out <- args[2]
edition <- utils::packageDescription("metafor", fields = "Version")
wanted <- q[["expected-version"]]
if (!is.null(wanted) && edition != wanted)
    skip(sprintf("Installed metafor %s. Select an Rscript providing requested release %s.", edition, wanted))
options(digits = 17L, na.action = "na.omit", contrasts = c("contr.treatment", "contr.poly"))
Sys.setlocale("LC_COLLATE", "C")
warnings <- character()
notice <- function(s) warnings <<- unique(c(warnings, s))
data <- withCallingHandlers(utils::read.delim(q$input, sep = "\t", quote = "\"", comment.char = "",
    colClasses = "character", row.names = NULL, check.names = FALSE, na.strings = NULL, fill = FALSE,
    fileEncoding = "UTF-8", stringsAsFactors = FALSE), warning = function(w) stop(conditionMessage(w)))
if (!nrow(data) || any(!nzchar(names(data))) || anyDuplicated(names(data)))
    stop("Supply a nonempty TSV with unique nonblank column names.")
factors <- as.character(q$factors)
mods <- c(as.character(q$moderators), factors)
selected <- c(q$effect, q$variance, q$se, q$study, q$weights, mods)
absent <- setdiff(selected, names(data))
if (length(absent)) stop("Missing selected column(s): ", paste(absent, collapse = ", "))
if (any(vapply(data[selected], function(x) any(grepl("[\r\n]", x)), logical(1))))
    stop("Use single-line input labels and field values.")

number <- function(label) {
    x <- data[[label]]
    missing <- is.na(x) | trimws(x) %in% c("", "NA", "NaN")
    v <- suppressWarnings(as.numeric(x))
    if (any(!missing & !is.finite(v))) stop("Expected finite numeric values in ", label)
    v[missing] <- NA_real_
    v
}
y <- number(q$effect)
if (!is.null(q$variance)) {
    v <- number(q$variance)
} else {
    se <- number(q$se)
    if (any(se <= 0, na.rm = TRUE)) stop("Study standard errors must be positive.")
    v <- se^2
}
if (any(v <= 0 | is.infinite(v), na.rm = TRUE)) stop("Study sampling variances must be finite and positive.")
w <- if (is.null(q$weights)) rep(1, length(y)) else number(q$weights)
if (any(w < 0, na.rm = TRUE)) stop("Custom study weights must be nonnegative.")
rows <- seq_len(nrow(data))
labels <- if (is.null(q$study)) as.character(rows) else data[[q$study]]
complete <- stats::complete.cases(y, v, w)
symbols <- if (length(mods)) paste0(".mod", seq_along(mods)) else character()
covars <- data.frame(row.names = rows)
for (i in seq_along(mods)) {
    name <- mods[i]
    if (name %in% factors) {
        x <- data[[name]]
        x[is.na(x) | x %in% c("", "NA")] <- NA_character_
    } else x <- number(name)
    complete <- complete & !is.na(x)
    covars[[symbols[i]]] <- x
}
if (any(!complete)) {
    n <- sum(!complete)
    if (q$na_action == "fail") stop(n, " incomplete row(s). Supply complete effects or choose --na-action omit.")
    notice(sprintf("Omitted %d incomplete row(s) among %d input rows.", n, length(rows)))
}
if (!any(complete) || !any(w[complete] > 0)) stop("Supply complete studies with at least one positive weight.")
indices <- rows[complete]
covars <- covars[complete,,drop = FALSE]
for (i in which(mods %in% factors)) {
    x <- factor(covars[[symbols[i]]])
    ref <- q$references[[mods[i]]]
    if (!is.null(ref)) {
        if (!ref %in% levels(x)) stop("Unobserved reference level for ", mods[i], ": ", ref)
        x <- stats::relevel(x, ref = ref)
    }
    covars[[symbols[i]]] <- x
}
call <- list(yi = y[complete], vi = v[complete], method = q$method, test = q$test,
             level = 100 * q$confidence)
if (!is.null(q$weights)) call$weights <- w[complete]
names_by_code <- c(intrcpt = "intrcpt")
if (length(mods)) {
    # Only internally generated symbols enter this formula. User names and levels stay data.
    form <- stats::reformulate(symbols, intercept = q$intercept)
    design <- stats::model.matrix(form, data = covars)
    terms <- colnames(design)
    for (j in seq_along(terms)) {
        i <- attr(design, "assign")[j]
        if (i != 0) names_by_code[terms[j]] <- paste0(mods[i], substring(terms[j], nchar(symbols[i]) + 1L))
    }
    call$mods <- design
    call$intercept <- FALSE
}
fit <- withCallingHandlers(do.call(metafor::rma.uni, call), warning = function(w) {
    notice(conditionMessage(w))
    invokeRestart("muffleWarning")
})
terms <- rownames(fit$beta)
if (!all(terms %in% names(names_by_code))) stop("Unexpected coefficient names returned by metafor.")
coef <- data.frame(term = unname(names_by_code[terms]), estimate = as.numeric(fit$beta), se = fit$se,
                   statistic = fit$zval, p = fit$pval, ci_lower = fit$ci.lb, ci_upper = fit$ci.ub)
model <- data.frame(k = fit$k, p = fit$p, tau2 = fit$tau2, I2 = fit$I2,
                    H2 = fit$H2, QE = fit$QE, QEp = fit$QEp, QM = fit$QM, QMp = fit$QMp)
weight_table <- data.frame(row = indices, study = labels[complete], effect = y[complete],
                           variance = v[complete], weight_percent = as.numeric(stats::weights(fit)))
write_result <- function(x, filename) {
    con <- file(file.path(out, filename), "wt", encoding = "UTF-8")
    on.exit(close(con))
    writeLines(paste(names(x), collapse = "\t"), con)
    utils::write.table(x, con, sep = "\t", quote = which(vapply(x, is.character, logical(1))),
                       qmethod = "double", row.names = FALSE, col.names = FALSE, na = "NA")
}
write_result(coef, "coefficients.tsv")
write_result(model, "model.tsv")
write_result(weight_table, "weights.tsv")
interval_status <- NULL
if (isTRUE(q$heterogeneity_ci)) {
    profile <- withCallingHandlers(stats::confint(fit, type = "QP", level = q$confidence),
        warning = function(w) { notice(conditionMessage(w)); invokeRestart("muffleWarning") })
    interval_status <- profile[c("ci.null", "lb.sign", "ub.sign")]
    if (isTRUE(profile$ci.null)) notice("The original Q-profile confidence set is empty; inspect runtime.json.")
    if (nzchar(profile$lb.sign) || nzchar(profile$ub.sign))
        notice("Original Q-profile endpoint has a bound indicator; consult lb.sign and ub.sign in runtime.json.")
    ci <- profile$random
    labels <- c("tau^2", "tau", "I^2(%)", "H^2")
    if (!all(labels %in% rownames(ci))) stop("Original metafor returned incomplete Q-profile parameters.")
    ci <- ci[labels,,drop = FALSE]
    write_result(data.frame(quantity = c("tau2","tau","I2","H2"), estimate = ci[,"estimate"],
        ci_lower = ci[,"ci.lb"], ci_upper = ci[,"ci.ub"]), "heterogeneity-ci.tsv")
}
jsonlite::write_json(list(operation = "fit-original", input_sha256 = q$input_sha256,
    metafor_version = edition, r_version = as.character(getRversion()), method = fit$method, test = fit$test,
    confidence = q$confidence, q_profile = interval_status, input_rows = nrow(data), omitted_rows = sum(!complete), k = fit$k, p = fit$p,
    warnings = as.list(warnings)), file.path(out, "runtime.json"), auto_unbox = TRUE, pretty = TRUE)
