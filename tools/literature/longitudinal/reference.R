#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Called from study.py after verifying all six pinned upstream files.
# The authors' R scripts document the models. Do not source them.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Run study.py --out NEW --rscript PATH")
if (!requireNamespace("nlme", quietly = TRUE)) {
    message("SKIP3. Install nlme for the chosen Rscript and rerun study.py in a new directory.")
    quit(status = 3L)
}
library(nlme)
options(contrasts = c("contr.treatment", "contr.poly"), digits = 17L, OutDec = ".")
root <- normalizePath(args[[1]], mustWork = TRUE)
write_tsv <- function(folder, file, x) {
    path <- file.path(folder, paste0(file, ".tsv"))
    stopifnot(!file.exists(path), is.data.frame(x), nrow(x) > 0L, !anyNA(x))
    for (k in names(x)) {
        v <- x[[k]]
        if (is.double(v)) {
            stopifnot(all(is.finite(v)))
            x[[k]] <- sprintf("%.17g", v)
        }
        stopifnot(!any(grepl("[\r\n\t]", as.character(x[[k]]))))
    }
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, eol = "\n")
}

# The column-major vectorization records each ordered pair, including zeros.
matrix_table <- function(m, terms) {
    stopifnot(all(dim(m) == length(terms)))
    data.frame(row = rep(terms, times = ncol(m)), column = rep(terms, each = nrow(m)),
               covariance = as.numeric(m))
}

read_figure <- function(name, rows, mice, groups) {
    f <- new.env(parent = emptyenv())
    load(file.path(root, "data", paste0(name, ".rdata")), envir = f)
    d <- f[[name]]
    stopifnot(is.data.frame(d), nrow(d) == rows, length(unique(d$mouse)) == mice,
              identical(levels(d$group), groups), identical(as.character(f$id.group$id), groups),
              !anyDuplicated(d[c("mouse", "day")]), !anyNA(d), all(d$volume >= 0))
    raw <- data.frame(subject = d$mouse, time = d$day, volume = d$volume, group = d$group)
    if (name == "Fig3g") raw <- cbind(raw, d[paste0("x", 1:5)])
    write_tsv(root, name, raw)
    write_tsv(root, paste0(name, "_groups"), data.frame(position = seq_along(groups), group = groups))
    f
}

export_fit <- function(fit, model, d, folder, x, y, terms, z, random_terms, k) {
    m <- fit$method
    dest <- file.path(folder, m)
    stopifnot(dir.create(dest))
    ll <- logLik(fit)
    tab <- summary(fit)$tTable
    beta <- fixef(fit)
    v <- vcov(fit)
    u <- ranef(fit)
    g <- as.matrix(getVarCov(fit, type = "random.effects"))
    subject <- as.character(d$mouse)
    ids <- row.names(u)
    mu <- as.numeric(fitted(fit, level = 0))
    expected <- as.numeric(fitted(fit, level = 1))
    err <- as.numeric(residuals(fit, level = 1, type = "response"))
    effects <- as.matrix(u)[match(subject, ids), , drop = FALSE]
    stopifnot(identical(names(beta), colnames(x)), identical(rownames(tab), names(beta)),
              identical(colnames(v), names(beta)), identical(rownames(v), names(beta)),
              identical(colnames(u), colnames(z)), setequal(ids, subject),
              nobs(fit) == length(y), max(abs(x %*% beta - mu)) < 1e-10,
              max(abs(mu + rowSums(z * effects) - expected)) < 1e-10,
              max(abs(y - expected - err)) < 1e-10)
    write_tsv(dest, "fit", data.frame(model = model, method = m, n = nobs(fit),
              subjects = nrow(u), df = attr(ll, "df"), logLik = as.numeric(ll),
              AIC = AIC(fit), BIC = BIC(fit), sigma = fit$sigma))
    # summary.lme uses adjustSigma=TRUE by default, whereas vcov.lme returns
    # the original covariance. Retain both without rescaling either one.
    write_tsv(dest, "fixed", data.frame(term = terms, estimate = tab[, "Value"],
              std_error = tab[, "Std.Error"], df = tab[, "DF"], statistic = tab[, "t-value"],
              p_value = tab[, "p-value"]))
    write_tsv(dest, "coefficients", data.frame(term = terms, estimate = as.numeric(beta)))
    write_tsv(dest, "covariance", matrix_table(v, terms))
    write_tsv(dest, "random", matrix_table(g, random_terms))
    # VarCorr's text matrix may round values. Use the underlying numeric
    # covariance and sigma for exact variance components and standard deviations.
    var <- c(diag(g), fit$sigma^2)
    write_tsv(dest, "variance", data.frame(term = c(random_terms, "residual"),
              variance = var, std_dev = sqrt(var)))
    write_tsv(dest, "subjects", data.frame(subject = rep(ids, times = ncol(u)),
              term = rep(random_terms, each = nrow(u)), estimate = as.numeric(as.matrix(u))))
    write_tsv(dest, "observations", data.frame(index = seq_along(y), subject = subject,
              time = d$day, response = y, marginal = mu, fitted = expected, residual = err))
    if (!is.null(k)) {
        stopifnot(ncol(k) == length(terms))
        write_tsv(dest, "contrasts", data.frame(contrast = rep(paste0("K", seq_len(nrow(k))), each = ncol(k)),
                  term = rep(terms, times = nrow(k)), weight = as.numeric(t(k))))
    }
}

fit_both <- function(model, d, fixed, random, random_design, terms, random_terms, k = NULL) {
    folder <- file.path(root, model)
    stopifnot(dir.create(folder))
    x <- model.matrix(fixed, d)
    z <- model.matrix(random_design, d)
    y <- as.numeric(model.response(model.frame(fixed, d)))
    design <- as.data.frame(x)
    names(design) <- terms
    write_tsv(folder, "design", data.frame(subject = d$mouse, time = d$day, response = y, design))
    write_tsv(folder, "terms", data.frame(kind = rep(c("fixed", "random"), c(ncol(x), ncol(z))),
              term = c(terms, random_terms), r_term = c(colnames(x), colnames(z))))
    original <- lme(fixed, data = d, random = random)
    maximum <- update(original, method = "ML")
    stopifnot(original$method == "REML", maximum$method == "ML")
    for (fit in list(original, maximum))
        export_fit(fit, model, d, folder, x, y, terms, z, random_terms, k)
    maximum
}

write_tsv(root, "runtime", data.frame(R = R.version.string, nlme = as.character(packageVersion("nlme"))))

# Fig2f.r, lines 25 and 75-76. Compare both fixed-effects formulas by ML.
a <- read_figure("Fig2f", 86L, 26L, c("Cas-9 control", "HNF4g KO"))
full <- fit_both("Fig2f", a$Fig2f, I(volume^(1/3)) ~ group * day, ~ 1 | mouse, ~ 1,
                 c("intercept", "ko", "day", "ko_day"), "intercept")
reduced <- fit_both("Fig2f_null", a$Fig2f, I(volume^(1/3)) ~ day, ~ 1 | mouse, ~ 1,
                    c("intercept", "day"), "intercept")
lrt <- anova(reduced, full)
stopifnot(diff(lrt$df) == 2L, lrt$L.Ratio[2] > 0, is.finite(lrt[["p-value"]][2]))
write_tsv(root, "lrt", data.frame(reduced = "Fig2f_null", full = "Fig2f", df = diff(lrt$df),
          statistic = lrt$L.Ratio[2], p_value = lrt[["p-value"]][2]))

# Fig3g.r, lines 26 and 84. Use the five deposited design columns.
b <- read_figure("Fig3g", 179L, 47L,
                 c("Cas-9 Vehicle", "Cas-9 GSK", "HNF4G-KO-Vehicle", "HNF4G-KO-GSK"))
stopifnot(identical(dim(b$K), c(4L, 6L)))
write_tsv(root, "Fig3g_knots", b$id.knot)
invisible(fit_both("Fig3g", b$Fig3g, I(volume^(1/3)) ~ 0 + x1 + x2 + x3 + x4 + x5,
                   ~ day | mouse, ~ day, paste0("x", 1:5), c("intercept", "day"), b$K[, 1:5]))

# Fig4a.r, lines 25-32 and 72-74. Group-specific slopes and no random intercept.
c4 <- read_figure("Fig4a", 54L, 19L, c("Cas-9", "Cas-9-FOXA1", "HNF4G-EV", "HNF4G+FOXA1"))
d4 <- c4$Fig4a
for (j in seq_len(c4$n.group))
    d4[[paste0("x", j)]] <- as.numeric(d4$group == c4$id.group$id[j]) * as.numeric(d4$day)
invisible(fit_both("Fig4a", d4, log1p(volume) ~ 0 + x1 + x2 + x3 + x4,
                   ~ day + 0 | mouse, ~ day + 0, paste0("x", 1:4), "day",
                   cbind(-1, diag(c4$n.group)[-1, -1])))
