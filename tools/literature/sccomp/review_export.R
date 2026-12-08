# Export exact source-fitted beta and independently executed Stan generated quantities.
# The generated-quantities R wrapper samples a permutation of the fitting draws.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
suppressPackageStartupMessages(library(sccomp))
suppressPackageStartupMessages(library(dplyr))
suppressPackageStartupMessages(library(data.table))
fit <- readRDS(args[1])
destination <- args[2]
dir.create(destination, recursive=TRUE, showWarnings=FALSE)
stopifnot(as.character(packageVersion("sccomp")) == "2.0.0")
model <- attr(fit,"model_input")
original <- attr(fit,"fit")
X <- model$X
Y <- model$y
stopifnot(identical(rownames(X),rownames(Y)))
samples <- rownames(X)
groups <- colnames(Y)
design <- data.frame(sample=samples, X, check.names=FALSE)
fwrite(design, file.path(destination,"design.tsv"), sep="\t")
fwrite(design[,c("sample","(Intercept)")], file.path(destination,"intercept-design.tsv"), sep="\t")
a <- original$draws("beta",format="draws_df")
K <- nrow(a)
B <- paste0("beta[",rep(seq_len(ncol(X)),length(groups)),",",rep(seq_along(groups),each=ncol(X)),"]")
coeff <- lapply(seq_along(B),function(i) data.frame(chain=a$.chain,draw=a$.iteration,
   parameter=colnames(X)[1+(i-1)%%ncol(X)],cell_group=groups[1+(i-1)%/%ncol(X)], beta=a[[B[i]]]))
fwrite(rbindlist(coeff), file.path(destination,"coefficients.tsv.gz"), sep="\t")
summarize <- function(formula,label){
    set.seed(99)
    rng <- sccomp:::replicate_data(fit,formula_composition=formula,formula_variability=~1,
                              number_of_draws=K,mcmc_seed=3854,cores=1)
    g <- rng$draws(variables=c("beta","mu"),format="matrix")
    base <- as.matrix(as.data.frame(a)[,B,drop=FALSE])
    gb <- as.matrix(g[,B,drop=FALSE])
    # Associate generated draws with their original chain + iteration. All draws must
    # have one matching complete beta vector within CmdStan's GQ CSV rounding.
    # 2.0.0 uses get_output_samples()=iter_sampling (per chain) as its cap
    # and indexes the flattened draws from 1 to that cap. Recreate its seeded
    # selection, verifying every beta against the selected original fit draws.
    n <- sccomp:::get_output_samples(original)
    stopifnot(n==nrow(g), n==250L, all(a$.chain[seq_len(n)]==1))
    perm <- integer(n); available <- seq_len(n)
    for(k in seq_len(n)){
        distances <- apply(abs(sweep(base[available,,drop=FALSE],2,gb[k,])),1,max)
        candidates <- available[distances<2e-5]
        stopifnot(length(candidates)>0)
        if(length(candidates)>1) stopifnot(nrow(unique(as.data.frame(base[candidates,,drop=FALSE])))==1)
        # A rejected HMC proposal can repeat an identical 22-coefficient draw.
        # Either copy gives exactly the same deterministic prediction for every group.
        perm[k] <- candidates[1]
        available <- setdiff(available,perm[k])
    }
    stopifnot(!length(available), !anyDuplicated(perm))
    if(label=="full"){
        selected <- rbindlist(coeff)[chain==1]
        fwrite(selected, file.path(destination,"coefficients-source-selected.tsv.gz"), sep="\t")
    }
    mus <- paste0("mu[",rep(seq_along(groups),length(samples)),",",rep(seq_along(samples),each=length(groups)),"]")
    tbl <- lapply(seq_along(mus),function(i)data.frame(
       sample=samples[1+(i-1)%/%length(groups)], cell_group=groups[1+(i-1)%%length(groups)],
       chain=a$.chain[perm],draw=a$.iteration[perm],proportion=as.numeric(g[,mus[i]])))
    fwrite(rbindlist(tbl),file.path(destination,paste0(label,"-stan.tsv.gz")),sep="\t")
    set.seed(99)
    pred <- sccomp_predict(fit,formula_composition=formula,number_of_draws=K,mcmc_seed=3854)
    fwrite(pred[,c("sample","cell_group","proportion_mean","proportion_lower","proportion_upper")],
           file.path(destination,paste0(label,"-source.tsv")),sep="\t")
}
summarize(~ time,"full")
summarize(~ 1,"intercept")
# In this release sccomp_calculate_residuals independently calls sccomp_predict
# on min(500, dim(fit)[1]) randomly selected draws. Export these exact source means
# and the public residuals, in addition to the all-draw numerical comparison.
set.seed(182)
res <- sccomp:::sccomp_calculate_residuals.sccomp_tbl(fit)
fwrite(res,file.path(destination,"residual-source.tsv"),sep="\t")
set.seed(182)
pred <- sccomp_predict(fit,number_of_draws=min(500,dim(original)[1]))
fwrite(pred[,c("sample","cell_group","proportion_mean")],file.path(destination,"residual-selected-source.tsv"),sep="\t")
diag <- original$diagnostic_summary()
summary <- original$summary("beta")
fwrite(data.frame(chains=length(unique(a$.chain)),draws=K,
  iterations_per_chain=nrow(a)/length(unique(a$.chain)),divergences=sum(diag$num_divergent),
  max_treedepth_hits=sum(diag$num_max_treedepth), maximum_beta_rhat=max(summary$rhat),
  min_beta_bulk_ess=min(summary$ess_bulk), min_beta_tail_ess=min(summary$ess_tail),
  source_predicted_draws=sccomp:::get_output_samples(original), residual_draws=min(500,dim(original)[1])),file.path(destination,"diagnostics.tsv"),sep="\t")
