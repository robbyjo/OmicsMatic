#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run from the verified source directory with Rscript --vanilla reference.R NEW.
# Requires the matching bacon 1.18.0 binary and R sources and EpiSmokEr 0.1.0.
# Inputs are synthetic except for EpiSmokEr's original six-sample example.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[1L]))
    stop("Supply one new directory. See docs/literature/ewas.md.")
root <- args[1L]
required <- c("bacon.dll", paste0("bacon/R/", c("BaconClass", "BaconMethods", "bacon"), ".R"),
              "smoke/R/SSc.R", "smoke/R/epismoker.R", "smoke/data/Illig_data.RData",
              "smoke/data/dummyBetaData.rda")
if (!all(file.exists(required))) {
    message("SKIP3. Restore the verified sources and platform-specific bacon binary. ",
            "Missing files: ", paste(required[!file.exists(required)], collapse = ", "))
    quit(status = 3L)
}
options(digits = 17, OutDec = ".")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
dyn.load("bacon.dll")
for (s in c("BaconClass", "BaconMethods", "bacon"))
    source(paste0("bacon/R/", s, ".R"))
source("smoke/R/SSc.R")
source("smoke/R/epismoker.R")
load("smoke/data/Illig_data.RData")
load("smoke/data/dummyBetaData.rda")
stopifnot(nrow(Illig_data) == 187L, !anyDuplicated(Illig_data$cpgs),
          identical(dim(dummyBetaData), c(1000L, 6L)))
if (!dir.create(root)) stop("Cannot create the new reference directory.")

# write.table formats numeric columns at reduced precision. Convert each double
# explicitly so a reader can recover the exact simulation input and chain.
write_tsv <- function(folder, name, x) {
    for (j in seq_along(x)) {
        if (is.double(x[[j]])) {
            v <- x[[j]]
            stopifnot(!any(is.infinite(v)))
            x[[j]] <- ifelse(is.na(v), "NA", sprintf("%.17g", v))
        }
    }
    write.table(x, file.path(folder, paste0(name, ".tsv")), quote = FALSE,
                sep = "\t", row.names = FALSE, col.names = TRUE, na = "NA", eol = "\n")
}

bacon_control <- function(name, n, niter, burnin, bins) {
    dest <- file.path(root, name)
    stopifnot(dir.create(dest))
    # Coprime stride permutes the normal quantiles in both sample sizes.
    # Add both signs of signal, including probes beyond the EWAS threshold.
    i <- seq_len(n)
    z <- 0.15 + 1.12 * qnorm((((i - 1) * 37) %% n + 0.5) / n)
    z[i %% 23L == 1L] <- z[i %% 23L == 1L] + 4
    z[i %% 23L == 2L] <- z[i %% 23L == 2L] - 4
    z[c(3L, 4L)] <- c(9.1, -9.2)
    stderr <- (5 + (i * 17) %% 19) / 100
    data <- data.frame(id = sprintf("probe%05d", i), b = z * stderr, se = stderr)
    write_tsv(dest, "input", data)

    set.seed(173)
    bc <- bacon(effectsizes = data$b, standarderrors = data$se, niter = niter,
                nburnin = burnin, nbins = bins, trim = 0.999, level = 0.05)
    chain <- bc@traces[, , 1L]
    stopifnot(identical(dim(chain), c(niter, 9L)), all(is.finite(chain)))
    colnames(chain) <- c(paste0("p.", 0:2), paste0("mu.", 0:2), paste0("sigma.", 0:2))
    write_tsv(dest, "trace", data.frame(iteration = seq_len(niter), chain))
    mu <- as.numeric(bias(bc))
    sigma <- as.numeric(inflation(bc))
    kept <- seq.int(burnin + 1L, niter)
    stopifnot(mu == mean(chain[kept, "mu.0"]), sigma == mean(chain[kept, "sigma.0"]),
              sigma > 0, is.finite(sigma))
    p <- as.vector(pval(bc))
    hit <- p < 3.6e-8
    adjusted <- data.frame(id = data$id, z = as.vector(tstat(bc, corrected = FALSE)),
                           z_INF = as.vector(tstat(bc)), beta_INF = as.vector(es(bc)),
                           se_INF = as.vector(se(bc)), P_INF = p, significant = tolower(as.character(hit)))
    stopifnot(all(is.finite(as.matrix(adjusted[, 2:6]))),
              all(adjusted$z == data$b / data$se), all(abs(adjusted$z_INF - adjusted$beta_INF / adjusted$se_INF) < 1e-12))
    write_tsv(dest, "adjusted", adjusted)
    write_tsv(dest, "fit", data.frame(mode = "estimated", bias = mu, inflation = sigma,
                                      n = n, used = n, significant = sum(hit)))
    message(sprintf("%s, n=%d, iterations=%d, burnin=%d, bias=%.17g, inflation=%.17g, hits=%d",
                    name, n, niter, burnin, mu, sigma, sum(hit)))
}

smoke_control <- function(name, beta, expected) {
    dest <- file.path(root, name)
    stopifnot(dir.create(dest))
    result <- epismoker(dataset = beta, method = "SSc")
    matched <- intersect(Illig_data$cpgs, rownames(beta))
    missing <- colSums(is.na(beta[matched, , drop = FALSE]))
    stopifnot(length(matched) == expected, identical(as.character(result$SampleName), colnames(beta)),
              all(is.na(result$smokingScore) == (missing > 0)))
    write_tsv(dest, "beta", data.frame(CpG = rownames(beta), beta, check.names = FALSE))
    write_tsv(dest, "scores", data.frame(sample = as.character(result$SampleName),
                                         smokingScore = result$smokingScore,
                                         matched_probes = length(matched), missing_values = as.integer(missing)))
    message(sprintf("%s, samples=%d, matched=%d, NA scores=%d", name, ncol(beta), length(matched), sum(missing > 0)))
}

bacon_control("binned", 4000L, 5000L, 2000L, 1000L)
bacon_control("unbinned", 150L, 100L, 30L, NULL)
smoke_control("dummy", dummyBetaData, 185L)
x <- matrix(((0:560 * 37) %% 101) / 100, 187L, 3L,
            dimnames = list(Illig_data$cpgs, c("A", "B", "C")))
smoke_control("full", x, 187L)
x[5L, 2L] <- NA_real_
smoke_control("partial", x[-c(1L, 2L), , drop = FALSE], 185L)
