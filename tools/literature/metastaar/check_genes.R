# Reconstruct the gene scores and trait-weighted LD directly from individual-level public genotypes.
args <- commandArgs(TRUE);setwd(normalizePath(args[1]));.libPaths(c(file.path(normalizePath(args[2]),"library"),.libPaths()))
suppressPackageStartupMessages({library(SeqArray);library(MetaSTAAR)})
key <- function(x) do.call(paste,c(unname(as.list(x[c("chr","pos","ref","alt")])),sep=":"))
read <- function(p) read.delim(p,check.names=FALSE)
results <- list()
for(gene in c("MSH6","TTN","GNAS")) {
    f <- seqOpen(paste0(gene,".gds"))
    ids <- as.character(seqGetData(f,"sample.id"));G <- seqGetData(f,"$dosage")
    info <- data.frame(chr=seqGetData(f,"chromosome"),pos=seqGetData(f,"position"),ref=seqGetData(f,"$ref"),alt=seqGetData(f,"$alt"))
    seqClose(f);stopifnot(!anyNA(G))
    if(gene=="GNAS") {
        y <- read("null127.tsv");y <- y$phenotype[match(ids,y$sample)]
        s <- read("GNAS-worker/results/scores.tsv")
        g <- G[,match(key(s),key(info)),drop=FALSE]
        flip <- colMeans(g)>1; g[,flip] <- 2-g[,flip]
        variance <- var(y)
        u <- drop(crossprod(g,y-mean(y)))/variance
        v <- (colSums(g^2)-colSums(g)^2/nrow(g))/variance
        tol <- max(abs(u-s$U),abs(v-s$V))
        stopifnot(tol<1e-8)
        files <- list.files("GNAS-worker/results",pattern="^GTSinvG",full.names=TRUE)
        block.cells <- 0
        for(p in files) {
            env <- new.env();m <- as.matrix(env[[load(p,env)]])
            if (!length(m)) next
            r <- match(rownames(m),s$pos);c <- match(colnames(m),s$pos)
            expected <- signif(crossprod(g[,r,drop=FALSE],g[,c,drop=FALSE])/variance,3)
            expected[outer(as.numeric(rownames(m)),as.numeric(colnames(m)),function(a,b)b-a>5e5) |
                     outer(seq_len(nrow(m)),seq_len(ncol(m)),`>`)] <- 0
            stopifnot(max(abs(expected-m)) < 1e-10);block.cells <- block.cells+length(m)
        }
        results[[gene]] <- list(samples=length(ids),input=nrow(info),worker_variants=nrow(s),max_score_variance_difference=tol,
                                weighted_ld_cells=block.cells,family="gaussian",covariates=0)
        next
    }
    samples <- lapply(1:3,function(i) read(paste0("C",i,".tsv")))
    stopifnot(setequal(unlist(lapply(samples,`[[`,"sample")),ids))
    pooled <- colMeans(G)/2; maf <- pmin(pooled,1-pooled)
    eligible <- maf>0 & maf<.001
    for (s in samples) {
        p <- colMeans(G[match(s$sample,ids),,drop=FALSE])/2
        eligible <- eligible & pmin(p,1-p)<.01
    }
    index <- which(eligible)
    reported <- read(file.path(paste0(gene,"-meta"),"results/variants.tsv"))
    stopifnot(setequal(key(reported),key(info[index,])))
    index <- match(key(reported),key(info))
    U <- rep(0,length(index)); cov <- matrix(0,length(index),length(index))
    for (s in samples) {
        g <- G[match(s$sample,ids),index,drop=FALSE]; flip <- colMeans(g)>1
        g[,flip] <- 2-g[,flip]
        fit <- glm(phenotype~x,s,family=binomial()); W <- fit$weights; X <- model.matrix(fit)
        gX <- crossprod(g,W*X)
        cov <- cov+signif(crossprod(g,W*g),3)-gX%*%solve(crossprod(X,W*X),t(gX))
        U <- U+drop(crossprod(g,s$phenotype-fitted(fit)))
    }
    MAC <- round(maf[index]*2*length(ids))
    stopifnot(identical(as.numeric(MAC),as.numeric(reported$MAC)))
    delta <- max(abs(reported$U-U),abs(reported$V-diag(cov)))
    stopifnot(delta < 1e-8)
    direct <- MetaSTAAR(list(info=data.frame(MAF=maf[index],MAC=MAC),U=U,cov=cov))
    vals <- c(direct$results_MetaSTAAR_O,direct$results_ACAT_O_MS,unlist(direct[grep("^results_MetaSTAAR_[SBA]_",names(direct))],use.names=FALSE))
    got <- read(file.path(paste0(gene,"-meta"),"results/tests.tsv"))$p
    diff <- max(abs(vals-got));stopifnot(length(vals)==length(got),diff<1e-7)
    results[[gene]] <- list(samples=length(ids),input=nrow(info),pooled_rare_variants=length(index),p_values=length(got),
                            case_count=sum(sapply(samples,function(s)sum(s$phenotype))),max_score_variance_difference=delta,max_p_difference=diff)
}
jsonlite::write_json(results,"gene-comparisons.json",auto_unbox=TRUE,pretty=TRUE,digits=16)
