# Rscript original_direct.R INPUT_DIR NORMALIZATION NEW_DIR
# This reference invokes MSstats directly on original R objects without using
# the packaged TSV parser, transaction wrapper or output-formatting code.
a <- commandArgs(TRUE)
stopifnot(length(a) == 3L, !file.exists(a[3L]))
suppressPackageStartupMessages(library(MSstats))
stopifnot(as.character(packageVersion("MSstats")) == "4.8.7",
          as.character(packageVersion("MSstatsConvert")) == "1.10.5")
dir.create(a[3L])
raw <- readRDS(file.path(a[1L], "source-input.rds"))
w <- readRDS(file.path(a[1L], "source-contrasts.rds"))
set.seed(1)
processed <- dataProcess(raw, normalization = if (a[2L] == "none") FALSE else a[2L],
                         use_log_file = FALSE, verbose = FALSE)
fitted <- groupComparison(w, processed, save_fitted_models = TRUE, use_log_file = FALSE, verbose = FALSE)
saveRDS(processed, file.path(a[3L], "processed.rds"))
saveRDS(fitted, file.path(a[3L], "fitted.rds"))
