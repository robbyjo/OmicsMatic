# Verify original/packaged identity, posterior calibration, gene projections and published class estimates.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
setwd(normalizePath(args[1],mustWork=TRUE))
condition <- args[2]
suppressPackageStartupMessages(library(scDist))
suppressPackageStartupMessages(library(ashr))
tab <- function(p) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,quote="",na.strings=NULL)
d <- paste0("direct-",condition)
pkg <- paste0("package-",condition)
direct <- tab(file.path(d,"results.tsv")); orig <- tab(file.path(pkg,"original","results.tsv")); native <- tab(file.path(pkg,"native","results.tsv"))
ord <- function(a) a[match(direct$cluster,a$cluster),,drop=FALSE]
orig <- ord(orig);native <- ord(native)
stopifnot(nrow(direct)==8L,identical(direct$cluster,orig$cluster),identical(direct$cluster,native$cluster))
f <- readRDS(file.path(d,"fit.rds"))
released <- tab("source-results.tsv"); released <- released[released$Knock_Down==condition,,drop=FALSE]
released <- released[match(direct$cluster,released$Cell_Type),,drop=FALSE]
stopifnot(identical(released$Cell_Type,direct$cluster))
pcD <- tab(file.path(d,"components.tsv"));pcO <- tab(file.path(pkg,"original","components.tsv"))
stopifnot(identical(pcD$cluster,pcO$cluster),identical(pcD$pc,pcO$pc))
relative <- function(x,y) max(abs(x-y)/pmax(1,abs(x),abs(y)))
pcs_error <- max(vapply(c("beta","se","df"),function(k)relative(pcD[[k]],pcO[[k]]),numeric(1)))
summary_error <- max(vapply(setdiff(names(direct),"cluster"),function(k)relative(direct[[k]],orig[[k]]),numeric(1)))
det_error <- max(vapply(c("D.hat","D.se","W"),function(k)relative(native[[k]],orig[[k]]),numeric(1)))
genes <- tab(file.path(pkg,"original","genes.tsv"))
ngenes <- tab(file.path(pkg,"native","genes.tsv"))
stopifnot(identical(genes$gene,ngenes$gene),identical(genes$cluster,ngenes$cluster))
gene_error <- relative(genes$beta.hat,ngenes$beta.hat)
gene_direct <- unlist(lapply(names(f$vals),function(cl)as.numeric(f$vals[[cl]]$beta.hat)),use.names=FALSE)
stopifnot(length(gene_direct)==nrow(genes))
direct_genes_error <- relative(gene_direct,genes$beta.hat)
set.seed(2641)
qc <- vector("list",nrow(orig))
for(i in seq_len(nrow(orig))) {
    cl <- orig$cluster[i]
    z <- pcO[pcO$cluster==cl,,drop=FALSE]
    fit <- ashr::ash(z$beta,z$se)
    samples <- ashr::get_post_sample(fit,200000)
    vals <- sqrt(rowSums(samples*samples))
    targets <- c(.5,.025,.975)
    forecast <- as.numeric(native[i,c("D.post.med","D.post.lb","D.post.ub")])
    lo <- vapply(forecast,function(x)mean(vals<x),numeric(1))
    hi <- vapply(forecast,function(x)mean(vals<=x),numeric(1))
    err <- max(pmax(0,lo-targets,targets-hi))
    obs <- c(orig$p.sum[i],orig$p.max[i]); pred <- c(native$p.sum[i],native$p.max[i])
    pooled <- (obs+pred)/2
    tol <- 6*sqrt(2*pooled*(1-pooled)/100000)+2/100001
    qc[[i]] <- list(class=cl,cdf_max_error=err,independent_p_mc_pass=all(abs(obs-pred)<=tol),
        published=list(median=released$Distance[i],low=released$Low[i],high=released$High[i],p=released[["P-Val"]][i]),
        replay=list(median=orig$D.post.med[i],low=orig$D.post.lb[i],high=orig$D.post.ub[i],p=orig$p.sum[i]),
        native=list(median=native$D.post.med[i],low=native$D.post.lb[i],high=native$D.post.ub[i],p=native$p.sum[i]),
        manuscript_interval_contains_replay_median=orig$D.post.med[i]>=released$Low[i] && orig$D.post.med[i]<=released$High[i])
}
plots <- list()
for(cl in if(condition=="sh4") c("RG","AC") else c("RG","AC","IPC-eN","eN")) for(n in c(5,3)){
    name <- paste0("plot-",cl,"-",n)
    source <- distGenes(f,cluster=cl,num_genes=n)$data
    java <- tab(file.path(pkg,name,"genes.tsv"))
    stopifnot(nrow(source)==nrow(java),identical(java$gene,f$gene.names))
    plots[[name]] <- list(rows=nrow(java),value_error=relative(source$value,java$beta.hat),
        labels_mismatching=sum(source$label!=java$label),colors_mismatching=sum(source$color!=java$color))
}
norm <- jsonlite::read_json(paste0(condition,"-normalization.json"),simplifyVector=TRUE)
result <- list(status="MEASURED",condition=condition,normalization=norm,direct_reference="scDist 1.1.5",
    classes=nrow(orig),pcs=nrow(pcO),signed_gene_rows=nrow(genes),
    direct_adapter_summary_relative_error=summary_error,direct_adapter_PC_relative_error=pcs_error,
    direct_adapter_gene_relative_error=direct_genes_error,native_deterministic_summary_relative_error=det_error,
    native_gene_relative_error=gene_error,posterior_oracle_draws=200000,posterior_oracle_seed=2641,
    max_native_CDF_error=max(vapply(qc,function(r)r$cdf_max_error,numeric(1))),
    native_null_tests_within_6_MC_SE=all(vapply(qc,function(r)r$independent_p_mc_pass,logical(1))),
    published_median_rank_spearman=cor(released$Distance,orig$D.post.med,method="spearman"),
    median_absolute_published_difference=median(abs(released$Distance-orig$D.post.med)),
    maximum_absolute_published_difference=max(abs(released$Distance-orig$D.post.med)),
    classes_with_replay_median_inside_published_interval=sum(vapply(qc,function(r)r$manuscript_interval_contains_replay_median,logical(1))),
    published_comparisons=qc,signed_plot_data=plots)
jsonlite::write_json(result,paste0("STUDY-",toupper(condition),"-COMPARISON.json"),pretty=TRUE,auto_unbox=TRUE,digits=16)
