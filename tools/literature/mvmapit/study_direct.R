# Direct calls to the unmodified CRAN package on the archived P242 software input.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4) stop("Usage: study_direct.R PANEL RELEASE LIBRARY NEW_OUT")
panel <- args[1]
release <- args[2]
.libPaths(c(normalizePath(args[3]),.libPaths()))
suppressPackageStartupMessages(library(mvMAPIT))
stopifnot(as.character(packageVersion("mvMAPIT"))==release)
if (!dir.create(args[4],recursive=TRUE)) stop("Output directory must be new")
read <- function(name) read.delim(file.path(panel,name),check.names=FALSE,colClasses="character")
g <- read("genotypes.tsv")
ph <- read("phenotypes.tsv")
x <- as.matrix(g[,-1,drop=FALSE]); storage.mode(x)<-"double"
rownames(x)<-g$variant
stopifnot(identical(colnames(x),ph$sample),!anyDuplicated(g$variant))
y <- matrix(as.numeric(ph$trait),nrow=1,dimnames=list("trait",ph$sample))
covs <- as.matrix(ph[,c("X1","X2","X3","X4")]); storage.mode(covs)<-"double"
focus <- scan(file.path(panel,"subset.txt"),what="",quiet=TRUE)
options(digits=17)
method_args <- list(default=list(),normal=list(test="normal"),hybrid=list(test="hybrid"),davies=list(test="davies"))
for (mode in c("plain","adjusted","focal-adjusted")) {
    loci <- if(mode=="focal-adjusted") focus else g$variant
    for (method in names(method_args)) {
        base <- list(X=x,Y=y,cores=1)
        if(mode!="plain") base$Z <- t(covs)
        if(mode=="focal-adjusted") base$variantIndex <- match(loci,rownames(x))
        result <- do.call(mvMAPIT::mvmapit,c(base,method_args[[method]]))
        pval <- result$pvalues
        pve <- result$pves
        stopifnot(nrow(pval)==nrow(x),nrow(pve)==nrow(x),identical(pval$id,pve$id))
        # Releases use the source row name if present, otherwise the row index.
        stopifnot(identical(pval$id,rownames(x)) || identical(pval$id,as.character(seq_len(nrow(x)))))
        idx <- match(loci,rownames(x))
        output <- data.frame(variant=loci,p_value=pval$p[idx],pve=pve$PVE[idx])
        if (!all(is.finite(output$p_value)) || !all(is.finite(output$pve))) stop("Nonfinite study-control results in ",mode,"/",method)
        write.table(output,file.path(args[4],paste0(mode,"-",method,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
    }
}
