# Measured numerical controls on the public R017 design and the R datasets::mtcars table.
# Only the two R017 cases use a study-specific design. The others test solver settings.
suppressPackageStartupMessages(library(glmnet))
stopifnot(as.character(packageVersion("glmnet")) == "4.1.8")
a <- commandArgs(TRUE)
stopifnot(length(a) == 2L, !dir.exists(a[2]), dir.create(a[2]))
options(digits = 17)
write_tsv <- function(x, p) write.table(x, p, quote = FALSE, sep = "\t", row.names = FALSE)
reference <- function(name, data, alpha, family = "gaussian") {
    base <- file.path(a[2], name)
    stopifnot(dir.create(base))
    write_tsv(data, file.path(base, "data.tsv"))
    # Round trip the same serialized values as the CLI.
    d <- read.delim(file.path(base, "data.tsv"), check.names = FALSE)
    for (mode in c("auto", "fixed", "tight")) {
        dir <- file.path(base, mode)
        stopifnot(dir.create(dir))
        grid <- if (mode == "auto") NULL else c(.3, .1, .03, .01)
        fit <- cv.glmnet(as.matrix(d[, -(1:3)]), d$response, family = family, alpha = alpha,
                         lambda = grid, foldid = d$fold, keep = TRUE, standardize = TRUE,
                         intercept = TRUE, thresh = if (mode == "tight") 1e-13 else 1e-7)
        b <- as.matrix(coef(fit$glmnet.fit))
        pred <- if (family == "binomial") plogis(fit$fit.preval) else fit$fit.preval
        l <- fit$lambda
        write_tsv(data.frame(lambda = l, cvm = fit$cvm, cvsd = fit$cvsd, nzero = fit$nzero),
                  file.path(dir, "path.tsv"))
        write_tsv(data.frame(lambda = rep(l, each = nrow(b)), term = rownames(b), coefficient = as.vector(b)),
                  file.path(dir, "coefficients.tsv"))
        write_tsv(data.frame(lambda = rep(l, each = nrow(d)), sample_id = d$sample_id, fold = d$fold,
                             prediction = as.vector(pred)), file.path(dir, "predictions.tsv"))
        write_tsv(data.frame(rule = c("lambda.min", "lambda.1se"),
                             lambda = c(fit$lambda.min, fit$lambda.1se)), file.path(dir, "selection.tsv"))
    }
}
for (family in c("binomial", "gaussian")) {
    d <- read.delim(file.path(a[1], paste0(family, ".tsv")), check.names = FALSE)
    stopifnot(nrow(d) == 1500L, ncol(d) == 53L)
    reference(paste0("R017-", family), d, .5, family)
    if (family == "binomial") reference("P170-control", d[, 1:23], 1, family)
}
cars <- function(k) {
    m <- datasets::mtcars
    data.frame(sample_id = rownames(m), fold = rep(seq_len(k), length.out = nrow(m)),
               response = m$mpg, m[, c("disp", "hp", "wt", "qsec", "cyl")])
}
reference("P076-control", cars(32), 0)
reference("R015-control", cars(4), .5)
reference("R040-base-control", cars(10)[, 1:7], .5)
reference("R040-extra-control", cars(10), .5)
