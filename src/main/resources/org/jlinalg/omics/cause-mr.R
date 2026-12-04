# Run pinned CAUSE estimation; the Java entry point supplies named arguments and stages outputs.
options(warn=1, digits=17)
args <- commandArgs(trailingOnly=TRUE)
stage <- args[1]
work <- args[2]
opt <- setNames(args[seq(4,length(args),2)], args[seq(3,length(args),2)])
getopt <- function(name, default=NULL) if (name %in% names(opt)) unname(opt[[name]]) else default
library_path <- getopt("r-library", path.expand("~/.local/opt/omicsmatic/cause/1.2.0/library"))
if (dir.exists(library_path)) .libPaths(c(file.path(dirname(library_path),"loo-2.4.1"),library_path,.libPaths()))
if (!requireNamespace("cause",quietly=TRUE) || as.character(packageVersion("cause")) != "1.2.0" ||
    !requireNamespace("loo",quietly=TRUE) || as.character(packageVersion("loo")) != "2.4.1") {
    message("SKIPPED: CAUSE 1.2.0, loo 2.4.1 and their R dependencies are required. Supply --r-library or install the pinned release.")
    quit(status=3)
}
library(cause)
globalCallingHandlers(warning=function(w) message("CAUSE WARNING: ", gsub("[\r\n]+"," ",conditionMessage(w))))
path <- function(name) file.path(work,name)
output <- function(name) file.path(work,"results",name)
tab <- function(x,f) write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
read_table <- function(file) {
    if (grepl("\\.rds$",file,ignore.case=TRUE)) return(readRDS(file))
    read.delim(file,check.names=FALSE,stringsAsFactors=FALSE,comment.char="",quote="",colClasses=c(snp="character"))
}
check_ids <- function(x) {
    x <- as.character(x)
    if (!length(x) || anyNA(x) || any(grepl("[[:space:]]",x)) || any(!nzchar(x)) || anyDuplicated(x))
        stop("Expected distinct, nonblank SNP identifiers without whitespace.")
    x
}
read_ids <- function(f) check_ids(readLines(f,warn=FALSE))
pthresh <- as.numeric(getopt("p-threshold","0.001"))
seed <- as.integer(getopt("seed","100"))
if (stage == "prepare") {
    if ("merged" %in% names(opt)) {
        X <- cause::new_cause_data(read_table(opt[["merged"]]))
    } else {
        a <- read_table(opt[["exposure"]])
        b <- read_table(opt[["outcome"]])
        check_ids(a$snp)
        check_ids(b$snp)
        X <- cause::gwas_merge(a,b)
    }
    X$snp <- check_ids(X$snp)
    if (getopt("direction","forward") == "reverse") {
        swapped <- X[,c("snp","beta_hat_2","seb2","beta_hat_1","seb1")]
        names(swapped) <- c("snp","beta_hat_1","seb1","beta_hat_2","seb2")
        X <- cause::new_cause_data(swapped)
    }
    saveRDS(X,path("merged.rds"),compress=FALSE)
    if ("ld-reference" %in% names(opt)) {
        p <- 2*pnorm(-abs(X$beta_hat_1/X$seb1))
        keep <- p < pthresh
        tab(data.frame(snp=X$snp[keep],p=p[keep]),path("candidates.tsv"))
    }
} else if (stage == "fit") {
    X <- readRDS(path("merged.rds"))
    ids <- read_ids(getopt("variants",path("clumped.txt")))
    if (!all(ids %in% X$snp)) stop("Model variant list contains SNPs absent from the harmonized data.")
    set.seed(seed)
    if ("nuisance-variants" %in% names(opt)) {
        nuisance <- read_ids(opt[["nuisance-variants"]])
    } else {
        n <- as.integer(getopt("nuisance-count","1000000"))
        if (n > nrow(X)) stop("Nuisance sample exceeds the number of harmonized variants. Supply --nuisance-count or --nuisance-variants explicitly.")
        nuisance <- sample(X$snp,n,replace=FALSE)
    }
    if (!all(nuisance %in% X$snp)) stop("Nuisance variant list contains unknown SNPs.")
    writeLines(nuisance,output("nuisance-variants.txt"))
    params <- cause::est_cause_params(X,nuisance)
    if (!isTRUE(params$converged)) stop("CAUSE nuisance parameter estimation did not converge. Inspect the input and diagnostics.")
    saveRDS(params,output("params.rds"))
    tab(params$mix_grid,output("mixture.tsv"))
    tab(data.frame(harmonized=nrow(X),nuisance=length(nuisance),candidate_ids=length(ids),rho=params$rho),output("run.tsv"))
    priors <- as.numeric(strsplit(getopt("q-beta","10"),",",fixed=TRUE)[[1]])
    elpds <- posterior <- pointwise <- list()
    for (i in seq_along(priors)) {
        b <- priors[i]
        set.seed(seed)
        fit <- cause::cause(X,params,variants=ids,pval_thresh=pthresh,qalpha=1,qbeta=b)
        f <- summary(fit)
        stopifnot(nrow(fit$elpd)==3, length(f$p)==1, is.finite(f$p))
        rows <- fit$elpd
        rows$id <- paste0("qbeta=",b)
        rows$q_beta <- b
        rows$upstream_p <- ifelse(rows$model1=="sharing" & rows$model2=="causal",f$p,NA_real_)
        elpds[[i]] <- rows
        posterior[[i]] <- do.call(rbind,lapply(seq_along(f$quants),function(j) {
            z <- f$quants[[j]]
            data.frame(q_beta=b,model=c("sharing","causal")[j],parameter=colnames(z),
                       median=z[1,],lower=z[2,],upper=z[3,],row.names=NULL)
        }))
        pts <- as.data.frame(fit$data)
        pts$q_beta <- b
        pts$pareto_k_sharing <- fit$loos[[2]]$diagnostics$pareto_k
        pts$pareto_k_causal <- fit$loos[[3]]$diagnostics$pareto_k
        pointwise[[i]] <- pts
        saveRDS(fit,output(paste0("fit-",i,".rds")))
    }
    tab(do.call(rbind,elpds),output("elpd.tsv"))
    tab(do.call(rbind,posterior),output("posterior.tsv"))
    tab(do.call(rbind,pointwise),output("variants.tsv"))
    writeLines(capture.output(sessionInfo()),output("session.txt"))
} else stop("Unknown CAUSE stage.")
