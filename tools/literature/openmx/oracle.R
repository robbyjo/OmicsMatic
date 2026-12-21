# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla oracle.R ABS_REFS ABS_EXISTING_EMPTY_OUTPUT
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply a reference directory and an existing empty output directory")
refs <- normalizePath(args[1], mustWork = TRUE)
out <- normalizePath(args[2], mustWork = TRUE)
stopifnot(dir.exists(refs), dir.exists(out), !length(list.files(out, all.files = TRUE, no.. = TRUE)))
suppressPackageStartupMessages(library(testthat))
suppressPackageStartupMessages(library(OpenMx))
stopifnot(as.character(packageVersion("OpenMx")) == "2.23.3")
mxOption(NULL, "Number of Threads", 1L)

emit <- function(frame, name) {
    for (j in seq_along(frame)) {
        column <- frame[[j]]
        if (is.double(column)) {
            stopifnot(all(is.finite(column) | is.na(column)))
            frame[[j]] <- ifelse(is.na(column), "NA", sprintf("%.17g", column))
        }
    }
    write.table(frame, file.path(out, name), quote = FALSE, sep = "\t", na = "NA",
                col.names = TRUE, row.names = FALSE)
}

run_demo <- function(version) {
    archive <- file.path(refs, paste0("OpenMx_", version, ".tar.gz"))
    member <- "OpenMx/demo/UnivariateTwinAnalysis_MatrixRaw.R"
    scratch <- tempfile("demo-", tmpdir = out)
    stopifnot(file.exists(archive), dir.create(scratch))
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    utils::untar(archive, files = member, exdir = scratch, tar = "internal")
    script <- file.path(scratch, member)
    stopifnot(file.exists(script))
    env <- new.env(parent = globalenv())
    source(script, local = env, echo = FALSE)

    # The demo reuses output variable names between fits. Read each fitted model directly.
    extract <- function(fit, model) {
        stopifnot(fit$output$status$code %in% c(0L, 1L))
        result <- data.frame(version = version, model = model,
                             A = as.numeric(mxEval(a * a, fit)),
                             C = as.numeric(mxEval(c * c, fit)),
                             E = as.numeric(mxEval(e * e, fit)),
                             intercept = as.numeric(mxEval(mean, fit)),
                             minus2ll = as.numeric(mxEval(objective, fit)))
        stopifnot(nrow(result) == 1L, all(is.finite(as.matrix(result[3:7]))))
        result
    }
    fits <- rbind(extract(env$twinACEFit, "ACE"), extract(env$twinAEFit, "AE"))
    # Keep the source's logged bmi1/bmi2 measurements and both twin slots, including NAs.
    original <- get("twinData", envir = env, inherits = TRUE)
    young <- original[original$zyg %in% c(1L, 3L), ]
    stopifnot(nrow(young) == nrow(env$mzData) + nrow(env$dzData),
              !anyNA(young$fam), !anyDuplicated(young$fam))
    twins <- data.frame(pair = rep(as.character(young$fam), each = 2),
                        twin = rep(1:2, times = nrow(young)),
                        zygosity = rep(ifelse(young$zyg == 1L, "MZ", "DZ"), each = 2),
                        bmi = as.vector(rbind(young$bmi1, young$bmi2)))
    list(fits = fits, twins = twins)
}

versions <- lapply(c("2.22.10", "2.23.3"), run_demo)
stopifnot(identical(versions[[1]]$twins, versions[[2]]$twins))
emit(do.call(rbind, lapply(versions, function(x) x$fits)), "demo.tsv")
emit(versions[[1]]$twins, "twins.tsv")

# Synthetic controls only. The pair counts follow R049, the measurements are generated here.
# Orthogonal pair-level draws give controlled second moments before rounding and ranking.
group <- function(n, zygosity) {
    z <- qr.Q(qr(cbind(1, matrix(rnorm(20L * n), nrow = n))))[, -1L] * sqrt(n)
    shared <- function(j) rep(z[, j], each = 2)
    separate <- function(j) as.vector(rbind(z[, j], z[, j + 1L]))
    latent <- function(j, a, c) {
        genetic <- shared(j)
        if (zygosity == "DZ") {
            genetic[seq.int(2L, 2L * n, 2L)] <- .5 * z[, j] + sqrt(.75) * z[, j + 1L]
        }
        sqrt(a) * genetic + sqrt(c) * shared(j + 2L) + sqrt(1 - a - c) * separate(j + 3L)
    }
    age <- round(51 + 8 * shared(1))
    BMI <- round(26 + 3 * (.6 * shared(2) + .8 * separate(3)), 1)
    adipocyte <- round(.56 + .035 * separate(5), 4)
    macrophage <- round(.08 + .012 * separate(7), 4)
    MVEC <- round(.11 + .016 * separate(9), 4)
    effects <- .015 * (age - 51) + .045 * (BMI - 26) +
        3 * (adipocyte - .56) - 5 * (macrophage - .08) + 6 * (MVEC - .11)
    u <- latent(11, .40, .24)
    v <- latent(16, .32, .25)
    # Binary fractions give intentional ties and exactly representable raw sums.
    x <- round(8 * (12 + effects + 1.6 * u)) / 8
    y <- round(8 * (8 - .6 * effects + .25 * u + 1.2 * v)) / 8
    data.frame(pair = rep(sprintf("%s%03d", zygosity, seq_len(n)), each = 2),
               twin = rep(1:2, n), zygosity, age, BMI, adipocyte, macrophage, MVEC, x, y)
}

normal_scores <- function(value) {
    stopifnot(all(is.finite(value)), all(value > 0), anyDuplicated(value) > 0L)
    qnorm((rank(value, ties.method = "average") - .5) / length(value))
}

controls <- function(tissue, mz, dz, seed) {
    set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion")
    raw <- rbind(group(mz, "MZ"), group(dz, "DZ"))
    stopifnot(nrow(raw) == 2L * (mz + dz), !anyNA(raw), all(as.matrix(raw[4:10]) > 0))
    name <- paste0(tissue, ".tsv")
    emit(raw, name)
    # Verify that raw files reproduce every operand and derived ordering used by this oracle.
    reread <- read.delim(file.path(out, name), colClasses = "character", check.names = FALSE)
    x <- as.numeric(reread$x)
    y <- as.numeric(reread$y)
    stopifnot(identical(x, raw$x), identical(y, raw$y),
              identical(x + y, raw$x + raw$y), identical(x / y, raw$x / raw$y))
    ranked <- raw[1:8]
    ranked$x <- normal_scores(x)
    ranked$total <- normal_scores(x + y)
    ranked$ratio <- normal_scores(x / y)
    emit(ranked, paste0(tissue, "-rank.tsv"))
}

controls("adipose", 105L, 138L, 4901L)
controls("serum", 88L, 107L, 4902L)
