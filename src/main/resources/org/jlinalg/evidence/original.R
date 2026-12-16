# SPDX-License-Identifier: GPL-3.0-or-later
# Read column names literally. No user input is evaluated as an R formula.
args <- commandArgs(TRUE)
op <- args[1]
seed <- as.integer(args[2])
count <- as.integer(args[3])
k <- as.integer(args[4])
family <- args[5]
packages <- switch(op, mclust=c(mclust="6.1.4"), gxeprs=c(GxEprs="1.2"),
                   clustimpute=c(ClustImpute="0.2.4"), nbclust=c(NbClust="3.0.1"),
                   factoextra=c(factoextra="2.2.0"))
for (p in names(packages)) {
    if (!requireNamespace(p,quietly=TRUE) || as.character(packageVersion(p))!=packages[[p]]) {
        message("Install ",p," ",packages[[p]]," with its dependencies.")
        quit(status=3)
    }
}
options(digits=17, warn=1, device=function(...) pdf(file=NULL))
d <- read.delim("matrix.tsv", fileEncoding="UTF-8", check.names=FALSE, colClasses="numeric", quote="", comment.char="")
id <- readLines("ids.txt",encoding="UTF-8")
stopifnot(length(id)==nrow(d))
save_table <- function(x,file="results.tsv") {
    stopifnot(nrow(x)>0)
    write.table(x,file=file,sep="\t",quote=FALSE,row.names=FALSE,fileEncoding="UTF-8")
}
withCallingHandlers({
set.seed(seed)
if (op=="mclust") {
    suppressPackageStartupMessages(library(mclust))
    # Process marker columns in input order, with one seed across markers.
    result <- lapply(names(d),function(name) {
        x <- d[[name]]
        fit <- Mclust(x,G=2,verbose=FALSE)
        stopifnot(!is.null(fit),fit$G==2,all(is.finite(fit$z)),length(fit$classification)==length(id))
        means <- vapply(1:2,function(i) mean(x[fit$classification==i]),numeric(1))
        stopifnot(all(is.finite(means)),is.finite(fit$bic))
        lo <- min(means)
        hi <- max(means)
        snr <- hi/lo
        if (!is.finite(snr) || snr<=0) warning("Nonpositive or undefined signal-to-noise ratio for ",name,". Inspect raw means.")
        write.table(data.frame(cell=id,marker=name,component=fit$classification,posterior1=fit$z[,1],posterior2=fit$z[,2]),
                    file="assignments.tsv",sep="\t",quote=FALSE,row.names=FALSE,
                    col.names=name==names(d)[1],append=name!=names(d)[1],fileEncoding="UTF-8")
        data.frame(marker=name,model=fit$modelName,bic=fit$bic,signal=hi,noise=lo,
                   snr=snr,log2_snr=suppressWarnings(log2(snr)))
    })
    save_table(do.call(rbind,result))
} else if (op=="clustimpute") {
    x <- as.matrix(d)
    stopifnot(all(colSums(is.finite(x))>=2),all(rowSums(is.finite(x))>=1),nrow(x)>k)
    fit <- ClustImpute::ClustImpute(d,nr_cluster=k,nr_iter=count,seed_nr=seed)
    z <- as.matrix(fit$complete_data)
    groups <- as.integer(fit$clusters)
    centers <- as.matrix(fit$centroids_matrix)
    stopifnot(all(dim(z)==dim(x)),all(is.finite(z)),all(z[!is.na(x)]==x[!is.na(x)]),
              length(groups)==nrow(x),identical(sort(unique(groups)),seq_len(k)),
              ncol(centers)==ncol(z),nrow(centers)==k,all(is.finite(centers)))
    dist <- sqrt(rowSums((z-centers[groups,,drop=FALSE])^2))
    save_table(data.frame(id=id,cluster=groups,distance=dist))
    save_table(data.frame(id=id,z,check.names=FALSE),"imputed.tsv")
    colnames(centers) <- colnames(z)
    save_table(data.frame(cluster=seq_len(k),centers,check.names=FALSE),"centroids.tsv")
} else if (op=="nbclust") {
    stopifnot(k>=4,k<nrow(d))
    fit <- NbClust::NbClust(as.matrix(d),distance="euclidean",min.nc=2,max.nc=k,method="kmeans",index="all")
    votes <- fit$Best.nc[1,]
    valid <- is.finite(votes) & votes>=2 & votes<=k
    stopifnot(any(valid))
    n <- tabulate(votes[valid],nbins=k)
    save_table(data.frame(clusters=2:k,votes=n[-1],top_vote=n[-1]==max(n)))
    save_table(data.frame(index=names(votes),clusters=votes,used=valid,criterion=fit$Best.nc[2,]),"indices.tsv")
    if (sum(n==max(n))!=1) warning("Tied top vote. Do not infer a unique optimal cluster count.")
    if (any(!valid)) warning("Some indices provided no in-range numeric vote. Review indices.tsv.")
} else if (op=="factoextra") {
    fit <- prcomp(as.matrix(d),center=TRUE,scale.=TRUE)
    scores <- factoextra::get_pca_ind(fit)$coord
    variables <- factoextra::get_pca_var(fit)$coord
    variance <- factoextra::get_eigenvalue(fit)
    stopifnot(all(is.finite(scores)),all(is.finite(variables)),all(is.finite(as.matrix(variance))))
    save_table(data.frame(id=id,scores,check.names=FALSE))
    save_table(data.frame(variable=names(d),variables,check.names=FALSE),"variables.tsv")
    save_table(data.frame(component=rownames(variance),variance,check.names=FALSE),"variance.tsv")
} else if (op=="gxeprs") {
    stopifnot(identical(names(d)[1:4],c("outcome","environment","additive","interaction")))
    y <- d$outcome
    if (family=="binary") stopifnot(identical(sort(unique(y)),c(0,1)))
    # The upstream routine merges on family ID only. Use one unique key per
    # aligned row for both identifiers, to prevent expansion or reordering.
    i <- seq_along(id)
    write.table(cbind(i,i,y),"phenotype",row.names=FALSE,col.names=FALSE)
    controls <- d[setdiff(names(d),names(d)[1:4])]
    write.table(data.frame(i,i,d$environment,0,controls),"covariates",row.names=FALSE,col.names=FALSE)
    add <- data.frame(FID=i,IID=i,PRS=d$additive)
    gxe <- data.frame(FID=i,IID=i,PRS=d$interaction)
    test <- if (family=="binary") GxEprs::summary_permuted_binary else GxEprs::summary_permuted_quantitative
    design <- cbind(1,scale(d$environment),scale(d$additive),scale(d$interaction),
                    scale(d$environment)*d$interaction,as.matrix(controls))
    if (family=="binary") design <- cbind(design,scale(d$environment)^2)
    if (qr(design)$rank<ncol(design) || !is.finite(sd(y)) || sd(y)==0)
        stop("Check for constant or collinear covariates and scores")
    ans <- test("phenotype","covariates",iterations=count,add_score=add,gxe_score=gxe)
    stopifnot(length(ans)==1,is.finite(ans),ans>=0,ans<=1)
    save_table(data.frame(family=family,n=nrow(d),iterations=count,p=ans))
} else stop("Unknown operation")
},warning=function(w) {
    cat(conditionMessage(w),"\n",file="warnings.txt",append=TRUE)
})
writeLines(c(op,R.version.string,names(packages),unname(packages)),"runtime.txt")
