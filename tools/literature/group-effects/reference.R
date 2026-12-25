# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla reference.R PUBLISHED_TSV NEW_DIR
# Independent Gaussian group-mean controls using only base R and stats.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !file.exists(args[1]) || file.exists(args[2]))
    stop("Supply an existing published TSV and a new output directory")
options(OutDec = ".", digits = 17)

# Read labels literally, including numeric-looking group names. The reported
# p-values are comparison targets and never enter the recalculation.
published <- read.delim(args[1], quote = "", comment.char = "", na.strings = NULL,
    check.names = FALSE, fileEncoding = "UTF-8",
    colClasses = c("character", "character", "numeric", "numeric", "numeric", "character"))
stopifnot(identical(names(published), c("stratum", "group", "n", "estimate", "se", "published_p")),
    nrow(published) > 0, all(nzchar(published$stratum)), all(nzchar(published$group)),
    !anyDuplicated(published[c("stratum", "group")]), all(is.finite(published$n)),
    all(published$n > 0 & published$n == floor(published$n)),
    all(is.finite(published$estimate)), all(is.finite(published$se) & published$se > 0))
published.df <- with(published, ave(n, stratum, FUN = function(k) sum(k) - length(k)))
stopifnot(all(published.df > 0))

out <- args[2]
if (!dir.create(out, recursive = TRUE)) stop("Cannot create the output directory")
save.tsv <- function(d, name) {
    for (j in which(vapply(d, is.numeric, logical(1)))) d[[j]] <- sprintf("%.17g", d[[j]])
    write.table(d, file.path(out, paste0(name, ".tsv")), sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8", eol = "\n")
}

# Synthetic data only. Unequal sample sizes and two different precision scales
# exercise both nuisance dispersion estimation and the known-variance fit.
control <- function(s, sizes, means, scale) {
    g <- rep(seq_along(sizes), sizes)
    i <- sequence(sizes)
    y <- means[g] + ((i * 17 + g * 3) %% 29 - 14) / 16 + ((i * 7 + g) %% 11 - 5) / 27
    se <- scale * (0.43 + ((11 * i + 7 * g) %% 23) / 27)
    data.frame(stratum = s, group = paste0("G", g), y, se, weight = 1 / se^2)
}
controls <- rbind(
    control("A", c(3, 5, 7, 9, 12, 17, 24, 39), c(-.9, .5, -.15, .7, .2, -.3, .95, .4), .7),
    control("B", c(31, 4, 10, 6, 3, 8, 14, 22), c(.1, -.2, .15, .1, -.05, .2, -.1, .05), 1.8))
save.tsv(controls, "controls")

# Preserve the coefficient tests from summary.glm. Evaluate the log tail
# separately to retain significance for p-values below double precision.
effects <- function(stratum, group, n, estimate, se, df, fixed = FALSE,
                    statistic = estimate / se, p = NULL) {
    if (fixed) {
        critical <- qnorm(.975)
        log.p <- log(2) + pnorm(-abs(statistic), log.p = TRUE)
        df <- NA_real_
    } else {
        critical <- qt(.975, df)
        log.p <- log(2) + pt(-abs(statistic), df, log.p = TRUE)
        if (is.null(p)) p <- 2 * pt(-abs(statistic), df)
    }
    data.frame(stratum, group, n, estimate, standard_error = se,
        reference = if (fixed) "normal" else "t", df, statistic, p_value = p,
        neg_log10_p = pmax(0, -log.p / log(10)), lower_95 = estimate - critical * se,
        upper_95 = estimate + critical * se, status = "tested", row.names = NULL)
}

compare <- function(d, profile) {
    d$group <- factor(d$group, levels = unique(d$group))
    s <- unique(d$stratum)
    fixed <- profile == "fixed"
    dispersion <- if (fixed) 1 else NULL
    test <- if (profile %in% c("unit", "weighted")) "F" else "Chisq"
    fit <- function(formula) {
        if (profile == "unit") glm(formula, data = d, family = gaussian())
        else glm(formula, data = d, family = gaussian(), weights = weight)
    }
    full <- fit(y ~ 0 + group)
    pooled <- fit(y ~ 1)
    # Each model estimates its own residual variance unless explicitly fixed.
    extract <- function(model, groups, n) {
        cf <- coef(summary(model, dispersion = dispersion))
        effects(s, groups, n, cf[, 1], cf[, 2], df.residual(model), fixed, cf[, 3], cf[, 4])
    }
    a <- anova(pooled, full, test = test, dispersion = dispersion)
    phi <- summary(full, dispersion = dispersion)$dispersion
    omnibus <- data.frame(stratum = s, n = nrow(d), groups = nlevels(d$group),
        null_deviance = deviance(pooled), residual_deviance = deviance(full),
        deviance_difference = a$Deviance[2], df_test = a$Df[2], df_residual = df.residual(full),
        dispersion = phi, test, statistic = if (test == "F") a$F[2] else a$Deviance[2] / phi,
        p_value = a[[ncol(a)]][2])
    list(effects = extract(full, levels(d$group), tabulate(d$group)),
         pooled = extract(pooled, "all", nrow(d)), anova = omnibus)
}

for (profile in c("unit", "weighted", "chisq", "fixed")) {
    fits <- lapply(split(controls, controls$stratum), compare, profile = profile)
    for (kind in c("effects", "pooled", "anova"))
        save.tsv(do.call(rbind, lapply(fits, "[[", kind)), paste0(profile, "-", kind))
}
save.tsv(with(published, effects(stratum, group, n, estimate, se, published.df)), "published-effects")
