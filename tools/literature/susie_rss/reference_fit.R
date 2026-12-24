# SPDX-License-Identifier: GPL-3.0-or-later
# Usage: Rscript --vanilla reference_fit.R NEW_DIRECTORY
# Exercise the original known-n susie_rss implementation. No package installation
# or source patching. All phenotypes in these examples are simulated.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Expected one new output directory")
dest <- args[[1L]]
if (file.exists(dest)) stop("Choose a fresh output directory")
if (!requireNamespace("susieR", quietly = TRUE) ||
    !requireNamespace("coloc", quietly = TRUE) ||
    packageVersion("susieR") != "0.14.2" || packageVersion("coloc") != "5.2.3") {
    message("SKIP3. Supply susieR 0.14.2 and coloc 5.2.3 in R_LIBS_USER to run this comparison.")
    quit(status = 3L)
}
if (!dir.create(dest, recursive = TRUE)) stop("Could not create a new output directory")
options(digits = 17, warn = 1)
writeLines(c(R.version.string, "susieR=0.14.2", "coloc=5.2.3",
             "estimate_residual_variance=FALSE", "estimate_prior_method=optim",
             "n_purity=Inf"), file.path(dest, "runtime.txt"))

# Use round-trip precision and LF endings, including on Windows.
tsv <- function(path, tab) {
    stopifnot(is.data.frame(tab), !anyDuplicated(names(tab)), !anyNA(tab))
    for (i in seq_along(tab)) {
        if (is.double(tab[[i]])) {
            stopifnot(all(is.finite(tab[[i]])))
            tab[[i]] <- sprintf("%.17g", tab[[i]])
        }
    }
    f <- file(path, "wb")
    on.exit(close(f))
    write.table(tab, f, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
}

run <- function(case, source, z, ld, n, L = 10L, scaled_prior_variance = 0.2,
                estimate_prior_variance = TRUE, tol = 0.001, max_iter = 100L,
                coverage = 0.95, min_abs_corr = 0.5, weights = NULL,
                ids = paste0("v", seq_along(z)), se = NULL) {
    p <- length(z)
    stopifnot(length(ids) == p, p >= L, p <= 1000L, !anyDuplicated(ids),
              identical(dim(ld), c(p, p)), max(abs(ld - t(ld))) < 1e-12,
              max(abs(diag(ld) - 1)) < 1e-12)
    dir <- file.path(dest, case)
    stopifnot(dir.create(dir))
    save <- function(file, tab) tsv(file.path(dir, file), tab)
    variants <- data.frame(variant_id = ids, z = as.numeric(z))
    if (!is.null(se)) {
        stopifnot(length(se) == p, all(se > 0))
        variants <- data.frame(variant_id = ids, beta = as.numeric(z) * se, standard_error = se)
    }
    if (!is.null(weights)) variants$prior_weight <- weights
    colnames(ld) <- ids
    save("variants.tsv", variants)
    save("ld.tsv", data.frame(variant_id = ids, ld, check.names = FALSE))
    # Re-read the same serialized inputs as Java, preserving ID spelling.
    variants <- read.delim(file.path(dir, "variants.tsv"), check.names = FALSE)
    matrix <- as.matrix(read.delim(file.path(dir, "ld.tsv"), row.names = 1, check.names = FALSE))
    stopifnot(identical(ids, variants$variant_id), identical(ids, rownames(matrix)),
              identical(ids, colnames(matrix)))
    scores <- if (is.null(se)) variants$z else variants$beta / variants$standard_error
    fit <- susieR::susie_rss(z = scores, R = matrix, n = n, L = L,
                             scaled_prior_variance = scaled_prior_variance,
                             estimate_prior_variance = estimate_prior_variance,
                             estimate_prior_method = "optim",
                             estimate_residual_variance = FALSE,
                             prior_weights = variants$prior_weight, tol = tol, max_iter = max_iter,
                             coverage = coverage, min_abs_corr = min_abs_corr, n_purity = Inf)
    stopifnot(isTRUE(fit$converged), fit$sigma2 == 1, nrow(fit$alpha) == L,
              ncol(fit$alpha) == p, length(fit$elbo) == fit$niter)
    save("elbo.tsv", data.frame(iteration = seq_along(fit$elbo), elbo = fit$elbo))
    save("pip.tsv", data.frame(variant_id = ids, pip = fit$pip,
                               posterior_mean = susieR::susie_get_posterior_mean(fit)))
    save("effects.tsv", data.frame(effect = seq_len(L), V = fit$V, lbf = fit$lbf))
    save("posterior.tsv", data.frame(effect = rep(seq_len(L), each = p),
            variant_id = rep(ids, times = L), alpha = as.vector(t(fit$alpha)),
            mu = as.vector(t(fit$mu)), mu2 = as.vector(t(fit$mu2)),
            lbf_variable = as.vector(t(fit$lbf_variable))))
    # Report literal upstream coverage separately from posterior mass computed
    # from the returned members. They can differ after filtering impure sets.
    sets <- data.frame(set = integer(), effect = integer(), coverage = double(),
                       min_abs_corr = double(), mean_abs_corr = double(),
                       median_abs_corr = double(), member_mass = double())
    members <- data.frame(set = integer(), effect = integer(), variant_id = character())
    s <- fit$sets
    for (i in seq_along(s$cs)) {
        effect <- s$cs_index[i]
        indices <- s$cs[[i]]
        sets <- rbind(sets, data.frame(set = i, effect = effect, coverage = s$coverage[i],
                    min_abs_corr = s$purity$min.abs.corr[i],
                    mean_abs_corr = s$purity$mean.abs.corr[i],
                    median_abs_corr = s$purity$median.abs.corr[i],
                    member_mass = sum(fit$alpha[effect, indices])))
        members <- rbind(members, data.frame(set = i, effect = effect, variant_id = ids[indices]))
    }
    save("sets.tsv", sets)
    save("members.tsv", members)
    message(case, "   variants=", p, "  iterations=", fit$niter, "  sets=", nrow(sets))
    data.frame(case, source, n, L, scaled_prior_variance, estimate_prior_variance,
               tol, max_iter, coverage, min_abs_corr, variants = p, niter = fit$niter,
               converged = fit$converged, sets = nrow(sets))
}

# susieR's example matrices preserve human genotype LD. In both contiguous
# windows, all nonzero simulated effects from response 1 lie inside the window.
data("N2finemapping", package = "susieR")
data("N3finemapping", package = "susieR")
data("SummaryConsistency", package = "susieR")
data("coloc_test_data", package = "coloc")

window_fit <- function(case, source, d, columns) {
    stopifnot(all(which(d$true_coef[, 1] != 0) %in% columns))
    X <- d$X[, columns]
    r <- drop(cor(X, d$Y[, 1]))
    z <- r * sqrt((nrow(X) - 2) / (1 - r^2))
    run(case, source, z, cor(X), nrow(X), ids = paste0(d$chrom, ":", d$pos[columns]))
}
coloc_fit <- function(key) {
    d <- coloc_test_data[[key]]
    stopifnot(identical(d$snp, colnames(d$LD)), identical(d$snp, rownames(d$LD)))
    run(paste0("coloc_", key), paste0("coloc_test_data ", key, " simulated"),
        d$beta / sqrt(d$varbeta), d$LD, d$N, ids = d$snp)
}

# Restore the known simulated flip only in the package's diagnostic example.
x <- SummaryConsistency
z_ref <- x$z
z_ref[x$flip_id] <- -z_ref[x$flip_id]
p <- 24L
idx <- seq_len(p)
ar <- outer(idx, idx, function(i, j) (-0.73)^abs(i - j))
z <- drop(ar %*% replace(numeric(p), c(4, 17), c(6.4, -5.8))) + 0.2 * cos(idx)
weights <- replace(1 + idx %% 3L, c(1, 4, 17), c(0, 12, 21))
# Two identical columns force an exact tie in the credible set.
tie <- diag(6)
tie[1, 2] <- tie[2, 1] <- 1
# L1 contains variants 1 and 2, but is filtered on purity. L2 is retained.
impure <- diag(6)
impure[1, 2] <- impure[2, 1] <- 0.4

# A simulated R045-like sensitivity pair, with and without invented annotation
# weights. The supplied lambda and GWAS summaries are not estimates from R045.
lambda <- 0.1
panel <- outer(1:40, 1:40, function(i, j) 0.9^abs(i - j))
adjusted <- (1 - lambda) * panel + lambda * diag(40)
scores <- drop(adjusted %*% replace(numeric(40), c(8, 29), c(6, -5))) + 0.3 * sin(1:40)
se <- seq(0.001, 0.04, by = 0.001)

cases <- rbind(
    window_fit("chr8", "N2finemapping columns 301-1000 simulated response 1", N2finemapping, 301:1000),
    window_fit("chr19", "N3finemapping columns 351-850 simulated response 1", N3finemapping, 351:850),
    run("reference", "SummaryConsistency simulated flip reversed", z_ref, x$ldref, 10000,
        ids = colnames(x$ldref)),
    coloc_fit("D1"), coloc_fit("D3"), coloc_fit("D4"),
    # R042 reports susieR 0.14.2, uniform priors and scaled_prior_variance=0.1.
    # This synthetic signed LD panel, n and effect count are independent test settings.
    run("signed", "Synthetic signed AR with R042 uniform priors and initial variance", z, ar, 1200,
        L = 5, scaled_prior_variance = 0.1),
    run("weighted", "Synthetic signed AR with nonuniform and zero weights",
        z, ar, 1200, L = 5, weights = weights, coverage = 0.9, tol = 1e-6),
    run("fixed", "Synthetic fixed prior variance", z, ar, 1200, L = 3,
        scaled_prior_variance = 0.02, estimate_prior_variance = FALSE, min_abs_corr = 0),
    run("null", "Synthetic null scores", numeric(p), ar, 1200, L = 3),
    run("tie", "Synthetic singular LD and tied scores", c(6, 6, -0.1, 0.2, 0, 0), tie,
        500, L = 1, coverage = 0.8),
    run("purity", "Synthetic filtered first set", c(7, 7, 6.2, 0.5, -0.2, 0.1), impure,
        2000, L = 2),
    run("r045", "Simulated R045 settings with lambda 0.1", scores, adjusted, 186689,
        L = 5, min_abs_corr = 0.5 * (1 - lambda), se = se),
    run("r045_weighted", "Simulated R045 settings with lambda 0.1 and annotation weights",
        scores, adjusted, 186689, L = 5, min_abs_corr = 0.5 * (1 - lambda),
        weights = replace(rep(1, 40), c(8, 29), c(3, 7)), se = se)
)
stopifnot(!anyDuplicated(cases$case), all(cases$converged))
tsv(file.path(dest, "cases.tsv"), cases)
