# Generate independent sccomp 2.0.0 prediction oracles for measured Tabula Muris FACS spleen.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages(library(sccomp))
suppressPackageStartupMessages(library(data.table))
fit <- readRDS(args[1]); root <- args[2]
stopifnot(as.character(packageVersion("sccomp")) == "2.0.0")
dir.create(root, recursive=TRUE, showWarnings=FALSE)
model <- attr(fit, "model_input"); X <- model$X
samples <- rownames(X); groups <- colnames(model$y)
stopifnot(length(samples) == 6L, length(groups) == 3L, all(c("B cell","T cell","macrophage") %in% groups))
source_sample <- rlang::as_name(attr(fit, ".sample")); source_group <- rlang::as_name(attr(fit, ".cell_group"))
source_value <- rlang::as_name(attr(fit,".count"))
raw <- fread(file.path(root,"observations-input.tsv"))
obs <- unique(data.frame(sample=raw[[source_sample]],cell_group=raw[[source_group]],count=raw[[source_value]]))
stopifnot(nrow(obs)==length(samples)*length(groups))
fwrite(obs, file.path(root,"observed.tsv"), sep="\t")
for (mode in c("full","intercept")) {
    out <- file.path(root,mode); dir.create(out,showWarnings=FALSE)
    formula <- if(mode=="full") attr(fit,"formula_composition") else ~1
    selected <- if(mode=="full") colnames(X) else "(Intercept)"
    write <- function(x,name) fwrite(x,file.path(out,name),sep="\t")
    write(data.frame(sample=samples,X[,selected,drop=FALSE],check.names=FALSE),"design.tsv")
    # Request the whole available source-selected draw set, as used by its residual helper.
    n <- min(500,sccomp:::get_output_samples(attr(fit,"fit")))
    set.seed(2871)
    gq <- sccomp:::replicate_data(fit,formula_composition=formula,formula_variability=~1,number_of_draws=n,mcmc_seed=8190,cores=1)
    original <- gq$draws(c("my_beta","mu"),format="matrix")
    stopifnot(nrow(original)==n)
    coefficients <- list(); truth <- list()
    for (i in seq_along(selected)) for (j in seq_along(groups)) {
        key <- sprintf("my_beta[%d,%d]",i,j)
        coefficients[[key]] <- data.frame(chain="",draw=seq_len(n),parameter=selected[i],cell_group=groups[j],beta=as.numeric(original[,key]))
    }
    for (i in seq_along(samples)) for (j in seq_along(groups)){
        key <- sprintf("mu[%d,%d]",j,i)
        truth[[key]] <- data.frame(sample=samples[i],cell_group=groups[j],draw=seq_len(n),proportion=as.numeric(original[,key]))
    }
    write(rbindlist(coefficients),"coefficients.tsv.gz")
    write(rbindlist(truth),"generated.tsv.gz")
    set.seed(2871)
    pred <- sccomp_predict(fit,formula_composition=formula,number_of_draws=n,mcmc_seed=8190)
    write(data.frame(sample=pred[[source_sample]],cell_group=pred[[source_group]],mean=pred$proportion_mean,
          lower=pred$proportion_lower,upper=pred$proportion_upper),"predictions.tsv")
}
set.seed(2871)
res <- sccomp:::sccomp_calculate_residuals.sccomp_tbl(fit)
fwrite(data.frame(sample=res[[source_sample]],cell_group=res[[source_group]],residual=res$residuals,exposure=res$exposure),
       file.path(root,"residuals.tsv"),sep="\t")
