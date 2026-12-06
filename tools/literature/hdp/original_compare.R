# Compare every retained posterior quantity field by field to the independently fitted/extracted original object.
a <- commandArgs(TRUE)
if (length(a)!=4) stop("Usage: original_compare.R ORIGINAL_DIR PACKAGED_DIR FIT_OR_EXTRACT METRICS_TSV")
library(hdp)
direct <- a[1]; packed <- a[2]; mode <- a[3]
read <- function(dir,name) read.delim(file.path(dir,name),check.names=FALSE,colClasses="character",quote="",comment.char="",na.strings="NaN")
original <- readRDS(file.path(direct,"direct.rds"))
raw <- readRDS(file.path(direct,"input.rds"))
chains0 <- if (is(raw,"hdpSampleChain")) list(raw) else chains(raw)
categories <- read(direct,"categories.tsv")[[1]]
nodes <- read(direct,"names.tsv")[[1]]
if (mode=="fit" && any(nodes=="prior_root")) nodes[seq_len(3)] <- c("@prior-root","@prior:technical_A","@prior:technical_B")
ident <- function(x,y) if (!identical(as.character(x),as.character(y))) stop("Ordered identifiers differ")
metrics <- list()
metric <- function(name,value) metrics[[name]] <<- value
eq <- function(x,y,name,atol=2e-12,rtol=2e-14) {
    x<-as.numeric(x);y<-as.numeric(y)
    if (length(x)!=length(y) || any(is.na(x)!=is.na(y)) || any(is.infinite(x)!=is.infinite(y))) stop(paste("Shape or missingness differs",name))
    inf <- is.infinite(x)
    if (any(inf) && !all(sign(x[inf])==sign(y[inf]))) stop(paste("Signed infinities differ",name))
    hit<-is.finite(x)
    dif<-abs(x[hit]-y[hit])
    if (any(dif>atol+rtol*abs(x[hit]))) stop(paste("Numerical disagreement",name,max(dif)))
    c(length(x),sum(!hit),if (any(hit)) max(dif) else 0)
}
ident(read(packed,"categories.tsv")[[1]],categories)
ident(read(packed,"node-labels.tsv")[[1]],nodes)
signal <- names(comp_categ_counts(original))
metric("node_count",length(nodes));metric("category_count",length(categories));metric("signals",numcomp(original))
summary <- read(packed,"summary.tsv")
metric("draws",nrow(comp_categ_counts(original)[[1]]))
eq(summary$components,numcomp(original),"signals",0,0)
eq(summary$draws,metrics$draws,"draws",0,0)
eq(summary$proportion_explained,prop.ex(original),"proportion")
for (axis in c("category","dp")) {
    cat_axis <- axis=="category"
    counts <- if (cat_axis) comp_categ_counts(original) else comp_dp_counts(original)
    dist <- if (cat_axis) comp_categ_distn(original) else comp_dp_distn(original)
    keys<-if (cat_axis) signal else nodes
    vals<-if (cat_axis) categories else signal
    actual<-read(packed,paste0(axis,"-counts.tsv.gz"))
    r<-nrow(counts[[1]])
    stopifnot(nrow(actual)==r*length(keys))
    ident(names(actual)[-(1:2)],vals)
    ident(actual[[1]],rep(keys,each=r))
    eq(actual[[2]],rep(seq_len(r),length(keys)),paste(axis,"draw index"),0,0)
    # Rows in each compressed file are block-major with draw as the minor index.
    tensor_values <- 0; tensor_missing <- 0
    for(i in seq_along(counts)) {
        ix<-(i-1L)*r+seq_len(r)
        res<-eq(as.matrix(counts[[i]]),as.matrix(actual[ix,-(1:2),drop=FALSE]),axis,0,0)
        tensor_values<-tensor_values+res[1];tensor_missing<-tensor_missing+res[2]
    }
    metric(paste0(axis,"_tensor_entries"),tensor_values)
    metric(paste0(axis,"_tensor_missing"),tensor_missing)
    actual<-read(packed,paste0(axis,"-distributions.tsv"))
    ident(actual[[1]],rep(keys,each=length(vals)));ident(actual[[2]],rep(vals,times=length(keys)))
    ctr<-0;worst<-0
    for(i in seq_along(counts)){
        ix<-(i-1L)*length(vals)+seq_along(vals)
        block<-as.matrix(counts[[i]])
        valid<-colSums(!is.na(block/rowSums(block,na.rm=TRUE)))
        eq(valid,actual$valid_draws[ix],"valid",0,0)
        for(j in c("mean","lower95","upper95")){
            val<-switch(j,mean=dist$mean[i,],lower95=dist$cred.int[[i]][1,],upper95=dist$cred.int[[i]][2,])
            m<-eq(val,actual[[j]][ix],paste(axis,j));ctr<-ctr+m[1];worst<-max(worst,m[3])
        }
    }
    metric(paste0(axis,"_distribution_values"),ctr);metric(paste0(axis,"_distribution_max_abs_error"),worst)
}
info<-read(packed,"chain-settings.tsv");post<-read(packed,"posterior-draws.tsv.gz");liks<-read(packed,"likelihood.tsv.gz")
stopifnot(nrow(info)==length(chains0),!anyDuplicated(info$chain))
if (mode=="fit") ident(info$chain,read(direct,"chains.tsv")$chain)
if (mode=="fit") {
    saved <- readRDS(file.path(packed,"posterior.rds"))
    stopifnot(length(saved)==length(chains0))
    for(i in seq_along(saved)){
        x<-saved[[i]];y<-chains0[[i]]
        # Check whole saved cluster histories including per-draw cluster identities.
        for(fun in list(clust_categ_counts,clust_dp_counts)){
            xx<-fun(x);yy<-fun(y);stopifnot(length(xx)==length(yy))
            for(j in seq_along(xx)){stopifnot(identical(dim(xx[[j]]),dim(yy[[j]])));eq(as.matrix(xx[[j]]),as.matrix(yy[[j]]),"saved cluster counts",0,0)}
        }
        left<-final_hdpState(x);right<-final_hdpState(y)
        stopifnot(identical(as.integer(ppindex(left)),as.integer(ppindex(right))),identical(as.integer(cpindex(left)),as.integer(cpindex(right))))
        for(j in seq_along(dp(left)))eq(dp(left)[[j]]@datass,dp(right)[[j]]@datass,"raw observations",0,0)
    }
    metric("saved_fitted_cluster_histories_equal",1)
}
expected_draws<-0;expected_liks<-0;maxlik<-0;maxcp<-0
for(i in seq_along(chains0)){
    ch<-chains0[[i]]; cfg<-hdp_settings(ch); lab<-info$chain[i]; draws<-post[post$chain==lab,,drop=FALSE];tr<-liks[liks$chain==lab,,drop=FALSE]
    eq(unlist(info[i,c("activation_seed","sampling_seed","burnin","draws","space","cpiter")]),c(activating_seed(final_hdpState(ch)),sampling_seed(ch),cfg$burnin,cfg$n,cfg$space,cfg$cpiter),"settings",0,0)
    eq(draws$draw,seq_len(cfg$n),"draws",0,0);eq(draws$iteration,cfg$burnin+seq_len(cfg$n)*cfg$space,"iterations",0,0)
    eq(draws$clusters,numcluster(ch),"clusters",0,0)
    cols<-paste0("cp_",seq_len(numconparam(final_hdpState(ch))));ident(names(draws)[-(1:4)],cols)
    err<-eq(as.matrix(draws[,cols,drop=FALSE]),cp_values(ch),"concentration");maxcp<-max(maxcp,err[3])
    eq(tr$iteration,seq_along(lik(ch)),"lik iteration",0,0)
    err<-eq(tr$log_likelihood,lik(ch),"likelihood");maxlik<-max(maxlik,err[3])
    expected_draws<-expected_draws+cfg$n;expected_liks<-expected_liks+length(lik(ch))
}
stopifnot(nrow(post)==expected_draws,nrow(liks)==expected_liks)
metric("chains",length(chains0));metric("retained_rows",expected_draws);metric("likelihood_rows",expected_liks);metric("likelihood_max_abs_error",maxlik);metric("concentration_max_abs_error",maxcp)
write.table(data.frame(metric=names(metrics),value=as.numeric(metrics)),a[4],sep="\t",row.names=FALSE,quote=FALSE)
