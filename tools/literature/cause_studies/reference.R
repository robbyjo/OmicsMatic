# Independent CAUSE calls on the original package authors' LDL/CAD data.
suppressPackageStartupMessages(library(cause))
stopifnot(as.character(packageVersion("cause")) == "1.2.0", as.character(packageVersion("loo")) == "2.4.1")
direction <- match.arg(commandArgs(TRUE)[1], c("forward", "reverse"))
dir.create(paste0("reference-", direction), showWarnings=FALSE)
out <- function(name) file.path(paste0("reference-", direction), name)
options(digits=17, warn=1)
X <- readRDS("LDL_CAD_merged.RDS")
if (direction == "reverse") {
    X <- X[, c("snp","beta_hat_2","seb2","beta_hat_1","seb1","A1","A2")]
    names(X)[2:5] <- c("beta_hat_1","seb1","beta_hat_2","seb2")
}
set.seed(100)
if (direction == "forward") {
    nuisance <- sample(X$snp, 1000000, replace=FALSE)
    candidates <- readRDS("top_ldl_pruned_vars.RDS")
    priors <- 10
} else {
    nuisance <- readRDS("genome_wide_pruned_vars.RDS")
    candidates <- nuisance
    priors <- c(2,10,100)
}
writeLines(candidates, out("candidates.txt"))
if (direction == "reverse") writeLines(nuisance, out("nuisance.txt"))
params <- est_cause_params(X, nuisance)
saveRDS(params, out("params.rds"))
stopifnot(isTRUE(params$converged))
for (b in priors) {
    set.seed(100)
    fit <- cause(X=X, param_ests=params, variants=candidates, pval_thresh=0.001, qalpha=1, qbeta=b)
    stopifnot(nrow(fit$elpd)==3, nrow(fit$data)>=5)
    saveRDS(fit,out(paste0("fit-",b,".rds")))
    cat("Compared", direction, b, nrow(fit$data), summary(fit)$p, "\n")
}
