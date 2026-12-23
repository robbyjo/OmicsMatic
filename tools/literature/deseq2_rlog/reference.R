# Use only through check.py. Write original DESeq2 results before starting Java.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(getRversion())=="4.6.1",as.character(packageVersion("DESeq2"))=="1.52.0")
options(warn=1)
matrix_out <- function(x,path,first="gene") {
    fields <- lapply(seq_len(ncol(x)),function(j) {
        if(is.integer(x)) as.character(x[,j]) else sprintf("%.17g",x[,j])
    })
    lines <- do.call(paste,c(list(rownames(x)),fields,sep="\t"))
    writeLines(c(paste(c(first,colnames(x)),collapse="\t"),lines),path)
}
column <- function(path,key,ids,field,values) {
    if(is.numeric(values)) values <- sprintf("%.17g",values)
    writeLines(c(paste(key,field,sep="\t"),paste(ids,values,sep="\t")),path)
}

reference <- function(name,x,fit="parametric",group=NULL,type="ratio",nf=NULL,
                      factors=NULL,prior=NULL,freeze=NULL,disp=NULL) {
    stopifnot(dir.create(name))
    route <- function(f) file.path(name,f)
    storage.mode(x) <- "integer"
    matrix_out(x,route("counts.tsv"))
    cd <- data.frame(row.names=colnames(x))
    if(!is.null(group)) {
        cd$group <- factor(group,levels=unique(group))
        column(route("groups.tsv"),"sample",colnames(x),"group",group)
    }
    design <- if(is.null(group)) ~1 else ~group
    d <- DESeqDataSetFromMatrix(x,cd,design)
    if(!is.null(nf)) {
        dimnames(nf) <- dimnames(x)
        matrix_out(nf,route("normalization-factors.tsv"))
        normalizationFactors(d) <- nf
    } else {
        if(!is.null(factors)) sizeFactors(d) <- factors else d <- estimateSizeFactors(d,type=type)
        column(route("factors.tsv"),"sample",colnames(x),"size_factor",sizeFactors(d))
    }
    if(is.null(disp)) {
        d <- estimateDispersionsGeneEst(d,quiet=TRUE)
        d <- estimateDispersionsFit(d,fitType=fit,quiet=TRUE)
    } else {
        d <- DESeq2:::getBaseMeansAndVariances(d)
        mcols(d)$dispFit <- disp
    }
    column(route("dispersions.tsv"),"gene",rownames(x),"dispersion",mcols(d)$dispFit)
    opts <- list(object=d,blind=FALSE)
    if(!is.null(prior)) opts$betaPriorVar <- prior
    if(!is.null(freeze)) {
        column(route("training.tsv"),"gene",rownames(x),"intercept",freeze)
        opts$intercept <- freeze
    }
    expected <- do.call(DESeq2::rlog,opts)
    z <- assay(expected)
    if(name=="P046") {
        direct <- as.matrix(read.delim("P046.tsv",row.names=1,check.names=FALSE))
        stopifnot(identical(dimnames(direct),dimnames(z)),max(abs(direct-z))<1e-12)
    }
    variance <- attr(expected,"betaPriorVar")
    b <- if(is.null(freeze)) mcols(expected)$rlogIntercept else freeze
    stopifnot(is.finite(variance),all(is.finite(z)),length(b)==nrow(x))
    column(route("intercepts.tsv"),"gene",rownames(x),"intercept",as.numeric(b))
    writeLines(sprintf("%.17g",variance),route("variance.txt"))
    matrix_out(z,route("expected.tsv"),"feature_id")

    # rlogData does not export iteration diagnostics. Use the same upstream
    # model and prior to recover them independently, checking its fitted values.
    n <- ncol(x)
    if(is.null(freeze)) {
        use <- !mcols(d)$allZero
        model <- cbind(Intercept=1,diag(n))
        penalty <- c(1e-6,rep(1/variance,n))
    } else {
        use <- is.finite(freeze)
        scaled <- normalizationFactors(d)
        if(is.null(scaled)) scaled <- matrix(rep(sizeFactors(d),each=nrow(x)),nrow=nrow(x))
        normalizationFactors(d) <- scaled*2^ifelse(use,freeze,-10)
        model <- diag(n)
        colnames(model) <- paste0("s",seq_len(n))
        penalty <- rep(1/variance,n)
    }
    active <- d[use,]
    f <- DESeq2:::fitNbinomGLMs(active,modelMatrix=model,lambda=penalty,
          renameCols=FALSE,alpha_hat=mcols(active)$dispFit,betaTol=1e-4,useOptim=FALSE,useQR=TRUE)
    fitted <- t(model %*% t(f$betaMatrix))
    if(!is.null(freeze)) fitted <- fitted+freeze[use]
    stopifnot(max(abs(fitted-z[use,,drop=FALSE]))<1e-10)
    it <- integer(nrow(x))
    it[use] <- f$betaIter
    column(route("iterations.tsv"),"gene",rownames(x),"iterations",it)
    cat(name,nrow(x),n,variance,sum(it==100),"\n")
}

counts <- as.matrix(read.delim("ds/counts.tsv",row.names=1,check.names=FALSE))
stopifnot(identical(dim(counts),c(59526L,14L)),sum(rowSums(round(counts))==0)==28970L)
reference("P046",round(counts))
load("airway.RData")
y <- attr(attr(attr(airway,"assays"),"data"),"listData")[[1]]
dimnames(y) <- list(attr(attr(attr(airway,"rowRanges"),"partitioning"),"NAMES"),
                    attr(attr(airway,"colData"),"rownames"))
info <- read.csv("sample_table.csv",row.names=1)
stopifnot(identical(dim(y),c(63677L,8L)),sum(y)==175516423,identical(rownames(info),colnames(y)))
reference("airway",y,group=info$dex)

# Additional designs cover explicit factors, offsets, priors, frozen masks and
# genuine local and mean trends on the public airway counts.
sub <- y[rowSums(y)>20,,drop=FALSE][1:2000,]
reference("local",sub,fit="local",type="poscounts")
reference("mean",sub,fit="mean",factors=seq(.65,1.35,length.out=ncol(sub)),prior=.25)
reference("matrix",sub,fit="mean",nf=outer(1:nrow(sub),1:ncol(sub),function(i,j) 1+0.15*sin(i+j)))
ctrl <- rbind(c(0,0,0,0),c(10,39,56,81),c(1,0,0,0),c(11,4,89,2),
             c(4,4,4,4),c(600,20,20,4),c(0,0,1,3))
dimnames(ctrl) <- list(paste0("row",1:7),paste0("s",1:4))
reference("frozen",ctrl,factors=c(.5,1,1.75,2),prior=.55,freeze=c(2.5,3,-Inf,1.25,-.5,8,1),
          disp=c(.6,.12,NA,.35,.14,.07,1.25))
