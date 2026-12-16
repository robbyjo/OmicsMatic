# SPDX-License-Identifier: GPL-3.0-or-later
# Direct reference for verify.py. The input contains sample IDs, phenotype and unscaled dosages.
args <- commandArgs(trailingOnly = TRUE)
pkgs <- c("doParallel", "Rcpp", "RcppArmadillo", "CompQuadForm", "truncnorm")
stopifnot(length(args) == 3, all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)))
options(digits = 17, warn = 1)
source(file.path(args[1], "MAPIT.R"))
Rcpp::sourceCpp(file.path(args[1], "MAPIT.cpp"))
data <- read.delim(args[2], check.names = FALSE)
X <- data.matrix(data[, -(1:2)])
X <- t(sweep(sweep(X, 2, colMeans(X)), 2, apply(X, 2, sd), "/"))
y <- data$trait
fit <- MAPIT1_Normal(X, y)
normal <- MAPIT(X, y, hybrid = FALSE, test = "normal")
hybrid <- MAPIT(X, y)
davies <- MAPIT(X, y, hybrid = FALSE, test = "davies")
ref <- data.frame(marker = rownames(X), estimate = fit$Est, se = fit$SE, normal = normal$pvalues,
                  hybrid = hybrid$pvalues, davies = davies$pvalues, pve = normal$pves)
stopifnot(isTRUE(all.equal(unname(fit$PVE), unname(hybrid$pves))),
          isTRUE(all.equal(unname(fit$PVE), unname(davies$pves))))
write.table(ref, args[3], row.names = FALSE, quote = FALSE, sep = "\t")
