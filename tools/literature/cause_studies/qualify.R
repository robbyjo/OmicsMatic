# Compare emitted tables and all model fits against separate original-package runs.
suppressPackageStartupMessages(library(cause))
tab <- function(file) read.delim(file,check.names=FALSE,stringsAsFactors=FALSE)
maxdiff <- function(a,b) {
    x <- as.numeric(a); y <- as.numeric(b)
    stopifnot(length(x)==length(y),identical(is.na(x),is.na(y)),identical(is.infinite(x),is.infinite(y)))
    ok <- is.finite(x)
    stopifnot(all(x[is.infinite(x)]==y[is.infinite(y)]))
    z <- max(c(0,abs(x[ok]-y[ok])))
    stopifnot(z<=1e-8*max(c(1,abs(x[ok]),abs(y[ok]))))
    z
}
runs <- list()
for (scenario in c("forward","reverse","panel")) {
    direct <- function(n) file.path(paste0("reference-",scenario),n)
    packaged <- function(n) file.path(paste0("packaged-",scenario),"results",n)
    dp <- readRDS(direct("params.rds")); pp <- readRDS(packaged("params.rds"))
    stopifnot(isTRUE(dp$converged),isTRUE(pp$converged),identical(dim(dp$mix_grid),dim(pp$mix_grid)))
    mixture_difference <- max(sapply(names(dp$mix_grid),function(n) maxdiff(dp$mix_grid[[n]],pp$mix_grid[[n]])))
    rho_difference <- maxdiff(dp$rho,pp$rho)
    meta <- tab(packaged("run.tsv"))
    elpds <- tab(packaged("elpd.tsv"))
    post <- tab(packaged("posterior.tsv"))
    snps <- tab(packaged("variants.tsv"))
    replay <- tab(packaged("comparisons.tsv"))
    priors <- if (scenario=="reverse") c(2,10,100) else 10
    details <- list()
    for (i in seq_along(priors)) {
        b <- priors[i]
        orig <- readRDS(direct(paste0("fit-",b,".rds")))
        fit <- readRDS(packaged(paste0("fit-",i,".rds")))
        direct_summary <- summary(orig)
        e <- elpds[elpds$q_beta==b,]
        v <- snps[snps$q_beta==b,]
        stopifnot(identical(orig$data$snp,fit$data$snp),identical(v$snp,orig$data$snp),
                  identical(e$model1,as.character(orig$elpd$model1)),identical(e$model2,as.character(orig$elpd$model2)))
        elpd <- max(sapply(c("delta_elpd","se_delta_elpd","z"),function(n)maxdiff(orig$elpd[[n]],e[[n]])))
        per_variant <- max(sapply(c("beta_hat_1","seb1","beta_hat_2","seb2","delta_elpd","prob_Z1_sharing","prob_Z1_causal"),
                                   function(n) maxdiff(orig$data[[n]],v[[n]])))
        scores <- replay[replay$id==paste0("qbeta=",b) & replay$model1=="sharing" & replay$model2=="causal",]
        stopifnot(nrow(scores)==1)
        p_diff <- maxdiff(direct_summary$p, scores$p_causal_over_sharing)
        if (direct_summary$p>0) stopifnot(abs(log(scores$p_causal_over_sharing)-log(direct_summary$p))<1e-8)
        diag_diff <- max(maxdiff(orig$loos[[2]]$diagnostics$pareto_k,v$pareto_k_sharing),
                         maxdiff(orig$loos[[3]]$diagnostics$pareto_k,v$pareto_k_causal))
        posterior_difference <- 0
        for (j in 1:2) {
            model <- c("sharing","causal")[j]
            values <- post[post$q_beta==b & post$model==model,]
            qq <- direct_summary$quants[[j]]
            stopifnot(identical(values$parameter,colnames(qq)),
                      isTRUE(all.equal(orig[[model]]$marge_post,fit[[model]]$marge_post,tolerance=1e-8)),
                      isTRUE(all.equal(orig[[model]]$joint_post,fit[[model]]$joint_post,tolerance=1e-8)))
            posterior_difference <- max(posterior_difference,maxdiff(qq[1,],values$median),
                                        maxdiff(qq[2,],values$lower),maxdiff(qq[3,],values$upper))
        }
        if (scenario=="panel") stopifnot(setequal(v$snp,tab(direct("plink.clumps"))$ID))
        details[[as.character(b)]] <- list(model_variants=nrow(v),causal_over_sharing_p=direct_summary$p,
            maximum_elpd_difference=elpd,maximum_variant_difference=per_variant,
            maximum_posterior_summary_difference=posterior_difference,maximum_pareto_k_difference=diag_diff,
            native_p_absolute_difference=p_diff,full_marginal_and_joint_grids_compared=TRUE)
    }
    runs[[scenario]] <- list(harmonized=meta$harmonized,nuisance=meta$nuisance,candidates=meta$candidate_ids,
        nuisance_rho=dp$rho,maximum_nuisance_mixture_difference=mixture_difference,rho_difference=rho_difference,fits=details)
}
a <- tab("dcm.tsv"); x <- tab("paper-dcm/results/comparisons.tsv"); y <- tab("paper-mdd/results/comparisons.tsv"); m <- tab("mdd.tsv")
stopifnot(nrow(x)==6,nrow(y)==18,identical(a$id,x$id),identical(m$id,y$id),
          sum(is.finite(y$p_causal_over_sharing))==6)
err <- maxdiff(a$published_p,x$p_causal_over_sharing)
zerr <- maxdiff(m$z,y$z)
controls <- list(invalid_input_exit=2L,missing_runtime_exit=3L,original_warning_prominent=TRUE)
stopifnot(file.exists("bad/WARNINGS.md"),file.exists("skip/WARNINGS.md"),
          !dir.exists("bad/results"),!dir.exists("skip/results"),
          any(grepl("CAUSE WARNING:",readLines("short-warning.log"),fixed=TRUE)))
ans <- list(runtime=list(cause=as.character(packageVersion("cause")),loo=as.character(packageVersion("loo")),R=R.version.string),
            runs=runs,studies=list(P088=list(comparisons=nrow(x),max_p_absolute_difference=err),
            P131=list(comparisons=nrow(y),max_z_absolute_difference=zerr,causal_tests=6L)),controls=controls)
jar <- Sys.getenv("OMICS", "omicsmatic-0.4.1.jar")
checksum <- system2("sha256sum",shQuote(jar),stdout=TRUE)
stopifnot(length(checksum)==1,grepl("^[0-9a-f]{64} ",checksum))
ans$jar_sha256 <- substr(checksum,1,64)
ans$cause_revision <- "8d86fc8e9a4509feec84b60b03a3048fe7562c4c"
ans$plink_comparator <- system2("plink2","--version",stdout=TRUE)[1]
jsonlite::write_json(ans,"QUALIFICATION.json",pretty=TRUE,auto_unbox=TRUE,digits=16)
