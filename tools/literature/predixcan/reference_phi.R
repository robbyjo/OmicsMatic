# SPDX-License-Identifier: GPL-3.0-or-later
# Called by verify_phi.py in a fresh directory containing the synthetic inputs.
pkgs <- c("tidyverse", "data.table", "RSQLite", "optparse", "dplyr", "tidyr", "DBI")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    message("SKIP3. Install these R packages before rerunning the reference check: ",
            paste(missing, collapse = ", "))
    quit(status = 3L)
}
save.tsv <- function(x, path) {
    for (key in names(x)) if (is.numeric(x[[key]])) x[[key]] <- sprintf("%.17g", x[[key]])
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
save.tsv(data.frame(package = c("R", pkgs),
                    version = c(R.version.string, vapply(pkgs, function(p)
                        as.character(packageVersion(p)), character(1)))), "versions.tsv")

# Independently check the diagnostics that the upstream script omits from its DB.
job <- read.delim("job.tsv", check.names = FALSE)
stopifnot(nrow(job) == 1000L)
avg <- colMeans(job)
chi.se <- vapply(job, sd, numeric(1)) / sqrt(nrow(job) - 1L)
phi <- pmax(0, (avg - 1 + 2 * chi.se) / (100000 * 0.9))
save.tsv(data.frame(gene = names(job), mean_chi = avg,
                    chi_se = ifelse(phi == 0, 0, chi.se), phi = phi), "job-reference.tsv")

# Each cell contributes one mean to an unweighted regression with a free intercept.
cells <- read.delim("inputs/settings.tsv")
design <- expand.grid(sample_size = c(2000, 6000, 10000, 14000, 16000, 18000, 20000),
                      h2 = c(0, 0.25, 0.5, 0.75, 1))
stopifnot(nrow(cells) == 35L, nrow(merge(cells, design)) == 35L,
          !anyDuplicated(cells[c("sample_size", "h2")]), !anyDuplicated(cells$path))
x <- cells$sample_size * cells$h2
means <- vapply(cells$path, function(path) {
    d <- read.delim(file.path("inputs", path), check.names = FALSE)
    stopifnot(nrow(d) == 1000L, identical(names(d), names(job)))
    colMeans(d)
}, numeric(ncol(job)))
fits <- lapply(seq_len(ncol(job)), function(i) {
    fit <- lm(means[i, ] ~ x)
    terms <- coef(summary(fit))
    stopifnot(df.residual(fit) == 33L)
    slope <- terms["x", "Estimate"]
    se <- terms["x", "Std. Error"]
    data.frame(gene = names(job)[i], intercept = terms["(Intercept)", "Estimate"],
               slope = slope, slope_se = se, phi = max(0, slope + se))
})
save.tsv(do.call(rbind, fits), "grid-reference.tsv")
