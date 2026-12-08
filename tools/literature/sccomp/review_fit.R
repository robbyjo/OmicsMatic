# Independent original fits on the observed GSE120575 time contrast.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3)
suppressPackageStartupMessages(library(sccomp))
suppressPackageStartupMessages(library(dplyr))
stopifnot(as.character(packageVersion("sccomp")) == "2.0.0")
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
counts <- read.delim(args[1], check.names = FALSE)
counts$time <- factor(counts$time, levels = c("Pre","Post"))
set.seed(as.integer(args[3]))
fit <- sccomp_estimate(counts, formula_composition = ~ time, formula_variability = ~ 1,
    .sample = sample, .cell_group = cell_group, .abundance = count,
    cores = 2, inference_method = "hmc", max_sampling_iterations = 500,
    mcmc_seed = as.integer(args[3]), sig_figs = 16,
    output_directory = file.path(args[2], "stan"), pass_fit = TRUE)
saveRDS(fit, file.path(args[2], "fit.rds"))
print(attr(fit,"fit")$diagnostic_summary())
