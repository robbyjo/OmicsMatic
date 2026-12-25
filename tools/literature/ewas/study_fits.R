#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run only with the releases and inputs checked by compare.py and compare_study.py.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2L]))
    stop("Use study_fits.R STUDY_DATA NEW. See docs/literature/ewas.md.")
traits <- c("Glucose", "HDL_cholesterol", "Total_cholesterol", "bmi", "body_fat", "whr")
files <- file.path(args[1L], paste0("Hannah_Smith_", traits, "_OSCA_EWAS_20methPCs.csv"))
if (!all(file.exists(c(files, "bacon.dll", "bacon/R/bacon.R")))) {
    message("SKIP3. Restore the six public study tables and bacon 1.18.0. See docs/literature/ewas.md.")
    quit(status = 3L)
}
dyn.load("bacon.dll")
for (s in c("BaconClass", "BaconMethods", "bacon"))
    source(paste0("bacon/R/", s, ".R"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
options(OutDec = ".")
stopifnot(dir.create(args[2L]))
for (i in seq_along(traits)) {
    # Match the P173 CSV layout exactly, without reading the published corrections into the fit.
    data <- read.csv(files[i], row.names = NULL,
                     colClasses = c(rep("NULL", 6), "numeric", "numeric", rep("NULL", 5)))
    stopifnot(identical(names(data), c("b", "se")), nrow(data) == 752722L,
              all(is.finite(data$b)), all(is.finite(data$se)), all(data$se > 0))
    set.seed(173)
    model <- bacon(effectsizes = data$b, standarderrors = data$se)
    chain <- model@traces[, , 1L]
    stopifnot(identical(dim(chain), c(5000L, 9L)), all(is.finite(chain)))
    trace <- as.data.frame(apply(chain, 2, function(x) sprintf("%.17g", x)))
    names(trace) <- c(paste0("p.", 0:2), paste0("mu.", 0:2), paste0("sigma.", 0:2))
    trace <- data.frame(iteration = seq_len(nrow(trace)), trace)
    write.table(trace, file.path(args[2L], paste0(traits[i], ".tsv")), sep = "\t",
                quote = FALSE, row.names = FALSE, eol = "\n")
    cat(sprintf("%s\t%.17g\t%.17g\t%d\n", traits[i], as.numeric(bias(model)),
                as.numeric(inflation(model)), sum(pval(model) < 3.6e-8)))
}
