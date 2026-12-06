# Export the published hdp count slots and direct package summaries for a private comparison.
suppressPackageStartupMessages(library(hdp))
suppressPackageStartupMessages(library(Matrix))
options(digits=17, scipen=999)
a <- commandArgs(TRUE)
stopifnot(length(a)==2L)
data <- a[1]
work <- a[2]
if (data == "edges") {
    i <- 0:29
    ccc <- list("0"=cbind(A=i, B=64-i, C=0),
                "P3"=cbind(A=c(1,0,rep(0,28)), B=c(2,0,rep(0,28)), C=rep(0,30)),
                "N1"=cbind(A=c(2,0,NA,rep(0,27)), B=c(1,0,1,rep(0,27)), C=c(NA,0,0,rep(0,27))))
    cdc <- list(root=matrix(0,30,3), leafA=cbind(i,64-i,0), leafB=cbind(rep(0,30),rep(0,30),rep(1,30)))
    source_stats <- function(counts) {
        dist <- lapply(counts,function(v) as.matrix(v) / rowSums(v,na.rm=TRUE))
        list(mean=t(sapply(dist,colMeans,na.rm=TRUE)), cred.int=lapply(dist,function(v) apply(v,2,function(y) {
            if (sum(is.finite(y)) < 2) return(c(NaN,NaN))
            as.numeric(round(coda::HPDinterval(coda::as.mcmc(y), .95),4))
        })))
    }
    cd <- source_stats(ccc)
    dd <- source_stats(cdc)
    totals <- vapply(ccc,function(v) mean(rowSums(v,na.rm=TRUE)),numeric(1))
    explained <- round(1-totals[1]/sum(totals),3)
    ncomp <- length(ccc)-1L
} else {
    fit <- readRDS(data)
    ccc <- comp_categ_counts(fit)
    cdc <- comp_dp_counts(fit)
    cd <- comp_categ_distn(fit)
    dd <- comp_dp_distn(fit)
    explained <- slot(fit,"prop.ex")
    ncomp <- slot(fit,"numcomp")
}
components <- names(ccc)
stopifnot(length(ccc)>0L, length(cdc)>0L,components[1]=="0",length(components)==ncomp+1L)
labels <- function(x, n) if (is.null(x)) as.character(seq_len(n)) else x
category <- labels(colnames(ccc[[1]]),ncol(ccc[[1]]))
nodes <- labels(names(cdc),length(cdc))
write_class <- function(file, axis, opposite, counts, oracle, groups, columns) {
    inp <- gzfile(file.path(work,paste0(file,"-counts.tsv.gz")),"wt")
    expected <- file(file.path(work,paste0(file,"-direct.tsv")),"wt")
    on.exit({close(inp);close(expected)})
    cat(paste(c(axis,"draw",columns),collapse="\t"),"\n",sep="",file=inp)
    cat(paste(c(axis,opposite,"valid_draws","mean","lower95","upper95"),collapse="\t"),"\n",sep="",file=expected)
    for (i in seq_along(counts)) {
        m <- as.matrix(counts[[i]])
        stopifnot(ncol(m)==length(columns))
        write.table(data.frame(group=groups[i],draw=seq_len(nrow(m)),m,check.names=FALSE),inp,
                    sep="\t",quote=FALSE,col.names=FALSE,row.names=FALSE,na="NA")
        valid <- colSums(is.finite(m/rowSums(m,na.rm=TRUE)))
        limits <- matrix(oracle$cred.int[[i]],nrow=2L)
        write.table(data.frame(group=groups[i],column=columns,valid=valid,mean=oracle$mean[i,],
                               lower=limits[1,],upper=limits[2,]),expected,
                    sep="\t",quote=FALSE,col.names=FALSE,row.names=FALSE,na="NaN")
    }
}
write_class("category","component","category",ccc,cd,components,category)
write_class("dp","dp","component",cdc,dd,nodes,components)
write.table(data.frame(draws=nrow(ccc[[1]]),components=ncomp,proportion_explained=explained),
            file.path(work,"summary-direct.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
