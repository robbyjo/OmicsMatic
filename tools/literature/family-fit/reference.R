#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Synthetic Generation Scotland-style controls for P173. No participant records.
# Rscript --vanilla reference.R <fresh-output-dir> [<source-root>]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 1:2 || file.exists(args[1L]))
    stop("Supply a new output directory and optionally the pinned CRAN source root.")
options(digits = 17, contrasts = c("contr.treatment", "contr.poly"))
suppressPackageStartupMessages({
    library(nlme)
    library(survival)
    library(bdsmatrix)
    library(Matrix)
})
versions <- c(kinship2 = "1.9.6", coxme = "2.2-18.1")
if (length(args) == 2L) {
    # Only trusted, checksum-verified CRAN sources. No package installation.
    modules <- list(kinship2 = c("pedigree", "kindepth", "kinship"),
                    coxme = c("bdsmatrix", "expand.nested", "formula", "coxmeMlist",
                              "lmekin.control", "lmekin"))
    for (pkg in names(versions)) {
        root <- file.path(args[2L], pkg)
        meta <- read.dcf(file.path(root, "DESCRIPTION"))
        stopifnot(meta[1L, "Package"] == pkg, meta[1L, "Version"] == versions[[pkg]])
        for (module in modules[[pkg]])
            sys.source(file.path(root, "R", paste0(module, ".R")), envir = globalenv())
    }
} else {
    for (pkg in names(versions)) {
        stopifnot(packageVersion(pkg) == package_version(versions[[pkg]]))
        suppressPackageStartupMessages(library(pkg, character.only = TRUE))
    }
}
if (!dir.create(args[1L], recursive = TRUE)) stop("Could not create output directory.")
write_tsv <- function(x, name) {
    write.table(x, file.path(args[1L], paste0(name, ".tsv")), row.names = FALSE,
                col.names = TRUE, quote = FALSE, sep = "\t", na = "NA", eol = "\n")
}

# Each pedigree includes both parents, even in families where neither is measured.
# Family, participant and array sample identifiers are separate axes.
set.seed(11739919, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
families <- 48L
ped <- do.call(rbind, lapply(seq_len(families), function(f) {
    n <- 5L + (f %% 4L)
    ids <- sprintf("P%03d_%02d", f, seq_len(n))
    data.frame(FID = sprintf("F%03d", f), IID = ids,
               father = c("0", "0", rep(ids[1L], n - 2L)),
               mother = c("0", "0", rep(ids[2L], n - 2L)),
               sex = c(1L, 2L, sample(1:2, n - 2L, replace = TRUE)))
}))
ped <- ped[sample.int(nrow(ped)), ]
write_tsv(ped, "pedigree")
tree <- with(ped, pedigree(IID, father, mother, sex, famid = FID, missid = "0"))
K <- as.matrix(kinship(tree))
stopifnot(setequal(rownames(K), ped$IID), identical(rownames(K), colnames(K)))
K <- K[ped$IID, ped$IID]
A <- 2 * K
related <- outer(ped$FID, ped$FID, "==")
stopifnot(all(K[!related] == 0), all(diag(K) == 0.5))
idx <- which(related, arr.ind = TRUE)
write_tsv(data.frame(FID = ped$FID[idx[, 1L]], IID1 = ped$IID[idx[, 1L]],
                     IID2 = ped$IID[idx[, 2L]], K = K[idx], A = A[idx]), "kinship")

n <- nrow(ped)
measured <- ped$father != "0" | as.integer(substring(ped$FID, 2L)) %% 2L == 0L
age <- round(runif(n, 22, 48) + 28 * (ped$father == "0"), 2L)
a <- (age - 42) / 15
s <- ped$sex - 1
signal <- function() as.numeric(t(chol(A)) %*% rnorm(n)) + rnorm(n, sd = 0.55)
ph <- data.frame(FID = ped$FID, IID = ped$IID, sample = sprintf("S%04d", sample.int(n)),
                 age = age,
                 bmi = 26 + 0.7*a + s + 1.7*signal(),
                 body_fat = 24 + 1.3*a + 6*s + 3.0*signal(),
                 whr = 0.91 + 0.02*a - 0.07*s + 0.06*signal(),
                 Glucose = 5.2 + 0.3*a - 0.2*s + 0.61*signal(),
                 HDL_cholesterol = 1.4 - 0.03*a + 0.3*s + 0.20*signal(),
                 Total_cholesterol = 5.1 + 0.2*a + 0.1*s + 0.55*signal())
ph <- ph[measured, ]
ph <- ph[sample.int(nrow(ph)), ]
ph[5:10] <- lapply(ph[5:10], round, digits = 7L)
# Inclusive body limits, strict WHR limit and different missing rows by trait.
ph$bmi[1:5] <- c(17, 50, 16.99, 50.01, NA)
ph$body_fat[6:10] <- c(8, 50, 7.99, 50.01, NA)
ph$whr[11:13] <- c(1.499, 1.5, NA)
ex <- ph[14:17, c("FID", "IID")]
ph$Glucose[18:19] <- c(25, NA)
ph$HDL_cholesterol[20:21] <- c(9, NA)
ph$Total_cholesterol[22:23] <- c(30, NA)
write_tsv(ph, "phenotypes")
write_tsv(ex, "exclude")

# https://github.com/marioni-group/Metabolic_trait/blob/bc694f9d813a461791debf852a8978178430ceb3/01_EWAS/01_Phenotype_investigation.R
body <- with(ph, which(bmi >= 17 & bmi <= 50 & body_fat >= 8 & body_fat <= 50 &
                       whr < 1.5 & !(IID %in% ex$IID)))
stopifnot(all(c(1L, 2L, 6L, 7L, 11L) %in% body), !any(c(3:5, 8:10, 12:17) %in% body))
ph$sex <- ped$sex[match(ph$IID, ped$IID)]
fits <- residuals_by_person <- list()
for (trait in names(ph)[5:10]) {
    if (trait %in% c("bmi", "body_fat", "whr")) {
        rows <- body
    } else {
        obs <- ph[[trait]]
        mu <- mean(obs, na.rm = TRUE)
        cut <- 4 * sd(obs, na.rm = TRUE)
        rows <- which(obs > mu - cut & obs < mu + cut)
    }
    d <- ph[rows, ]
    d$y <- if (trait == "bmi") log(d$bmi) else d[[trait]]
    # Keep exactly the fitted rows of 2K in their input order. Use a dense
    # bdsmatrix tail so coxme's R code does not need the sparse C converter.
    kin <- A[d$IID, d$IID]
    kin <- bdsmatrix(blocksize = integer(0), blocks = numeric(0),
                     rmat = kin, dimnames = dimnames(kin))
    stopifnot(identical(as.matrix(kin), A[d$IID, d$IID]))
    for (mode in c("ML", "REML")) for (optimizer in c("BFGS", "Brent")) {
        # Keep the original BFGS default. A second fit profiles the scalar
        # log variance ratio independently with bounded optimization.
        control <- if (optimizer == "BFGS") lmekin.control() else
            lmekin.control(optpar = list(method = "Brent", lower = -15, upper = 15,
                                          control = list(reltol = 1e-11)))
        # Literal R formula in the study does not add an arithmetic square.
        # The REML sensitivity fit uses the article's explicit quadratic term.
        if (mode == "ML") {
            fit <- lmekin(y ~ age + age^2 + factor(sex) + (1 | IID),
                          data = d, varlist = kin, control = control, na.action = na.exclude, x = TRUE)
        } else {
            fit <- lmekin(y ~ age + I(age^2) + factor(sex) + (1 | IID),
                          data = d, varlist = kin, control = control, na.action = na.exclude, x = TRUE, method = "REML")
        }
        b <- fit$coefficients$fixed
        se <- sqrt(diag(fit$var))
        u <- fit$coefficients$random[[1L]][d$IID]
        e <- as.numeric(fit$residuals)
        quadratic <- mode == "REML"
        stopifnot(fit$method == mode, fit$n == nrow(d), length(b) == 3L + quadratic,
                  length(se) == length(b), length(fit$vcoef[[1L]]) == 1L,
                  all(is.finite(c(b, se, u, e, fit$loglik, fit$sigma, fit$vcoef[[1L]]))),
                  fit$sigma > 0, fit$vcoef[[1L]] > 0, sd(e) > 0,
                  all(abs(d$y - as.vector(fit$x %*% b) - u - e) < 1e-9))
        key <- paste(mode, trait, optimizer)
        fits[[key]] <- data.frame(optimizer = optimizer, mode = mode, trait = trait, n = fit$n,
            intercept = b[1L], age = b[2L], age2 = if (quadratic) b[3L] else NA,
            sex = tail(b, 1L), intercept_se = se[1L], age_se = se[2L],
            age2_se = if (quadratic) se[3L] else NA, sex_se = tail(se, 1L),
            sigma2 = fit$sigma^2, var_family = as.numeric(fit$vcoef[[1L]]),
            loglik = fit$loglik, row.names = NULL)
        residuals_by_person[[key]] <- data.frame(optimizer = optimizer, mode = mode, trait = trait,
            FID = d$FID, IID = d$IID, sample = d$sample, residual = e,
            z = as.numeric(scale(e)), random = as.numeric(u))
    }
}
write_tsv(do.call(rbind, fits), "fits")
write_tsv(do.call(rbind, residuals_by_person), "residuals")
cat("Generated", length(fits), "R models for", nrow(ph), "phenotyped subjects in",
    families, "synthetic pedigrees.\n")
