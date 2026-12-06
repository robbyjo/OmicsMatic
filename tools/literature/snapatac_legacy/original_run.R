# Standalone reference calls for publicly released SnapATAC and 10x inputs.
# Run Rscript --vanilla original_run.R input-root demo|cortex|paired new-output-dir
args <- commandArgs(TRUE)
root <- normalizePath(args[1])
mode <- args[2]
out <- args[3]
stopifnot(!dir.exists(out), dir.create(out,recursive=TRUE))
suppressPackageStartupMessages(library(SnapATAC))
suppressPackageStartupMessages(library(GenomicRanges))
suppressPackageStartupMessages(library(Matrix))
options(digits=17)
tab <- function(x, path) write.table(x,path,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
gr.table <- function(gr) {
    label <- names(gr)
    if(is.null(label) || anyNA(label) || any(!nzchar(label))) {
        label <- paste0(seqnames(gr),":",start(gr),"-",end(gr))
    }
    data.frame(feature=label,chromosome=as.character(seqnames(gr)),start=start(gr),end=end(gr),strand=as.character(strand(gr)))
}
exchange <- function(x,slot.name,name) {
    dest <- file.path(out,name)
    stopifnot(dir.create(dest))
    m <- slot(x,slot.name)
    gr <- if(slot.name=="bmat") x@feature else x@peak
    Matrix::writeMM(Matrix::t(m),file.path(dest,"matrix.mtx"))
    tab(gr.table(gr),file.path(dest,"features.tsv"))
    tab(data.frame(cell=x@barcode),file.path(dest,"cells.tsv"))
}
if(mode=="demo") {
    source <- file.path(root,"source")
    e <- new.env()
    load(file.path(source,"data","demo.sp.rda"),envir=e)
    x <- e$demo.sp
    saveRDS(x,file.path(out,"demo.rds"))
    exchange(x,"bmat","rdata-bmat")
    exchange(x,"pmat","rdata-pmat")
    original <- createSnap(file=file.path(source,"inst","extdata","demo.snap"),sample="demo")
    exchange(addBmatToSnap(original,bin.size=100000),"bmat","snap-bmat")
    exchange(addPmatToSnap(original),"pmat","snap-pmat")
}
if(mode=="paired") {
    input <- file.path(root,"interchange","paired")
    read <- function(file) read.delim(file.path(input,file),check.names=FALSE,stringsAsFactors=FALSE)
    accessibility <- as(t(readMM(file.path(input,"matrix.mtx"))),"CsparseMatrix")
    peaks <- read("features.tsv")
    wins <- read("windows.tsv")
    expr <- read("expression.tsv")
    cells <- read("cells.tsv")$cell
    stopifnot(identical(expr$cell,cells))
    dimnames(accessibility) <- list(cells,peaks$feature)
    x <- SnapATAC::newSnap()
    x@barcode <- cells
    x@sample <- rep("healthy-PBMC",length(cells))
    x@pmat <- accessibility
    x@peak <- GRanges(peaks$chromosome,IRanges(peaks$start,peaks$end),strand=peaks$strand)
    names(x@peak) <- peaks$feature
    counts <- as.matrix(expr[,-1,drop=FALSE])
    rownames(counts) <- cells
    x@gmat <- Matrix(counts,sparse=TRUE)
    results <- lapply(seq_len(nrow(wins)),function(i) {
        w <- wins[i,]
        interval <- GRanges(w$chromosome,IRanges(w$start,w$end),strand=w$strand)
        fit <- SnapATAC::predictGenePeakPair(x,"pmat",gene.name=w$gene,gene.loci=interval,do.par=FALSE)
        data.frame(gene=w$gene,gr.table(fit),beta=fit$beta,stde=fit$stde,zvalue=fit$zvalue,Pval=fit$Pval,logPval=fit$logPval)
    })
    tab(do.call(rbind,results),file.path(out,"links.tsv"))
}
if(mode=="cortex") {
    input <- file.path(root,"interchange","cortex","cortex-5kb.snap")
    x <- createSnap(file=input,sample="cortex")
    x <- addBmatToSnap(x,bin.size=5000)
    exchange(x,"bmat","counts")
    x <- makeBinary(x,mat="bmat")
    blacklist <- read.table(gzfile(file.path(root,"refs","mm10-blacklist.bed.gz")))
    mask <- GRanges(blacklist[,1],IRanges(blacklist[,2],blacklist[,3]))
    black <- unique(queryHits(findOverlaps(x@feature,mask)))
    n.raw <- ncol(x@bmat)
    if(length(black)) x <- x[,-black,mat="bmat"]
    chromosomes <- seqlevels(x@feature)[grep("random|chrM",seqlevels(x@feature))]
    if(length(chromosomes)) {
        exclude <- grep(paste(chromosomes,collapse="|"),x@feature)
        if(length(exclude)) x <- x[,-exclude,mat="bmat"]
    }
    before.coverage <- ncol(x@bmat)
    cov <- log10(Matrix::colSums(x@bmat)+1)
    cutoff <- quantile(cov[cov>0],0.95)
    x <- x[,which(cov>0 & cov<=cutoff),mat="bmat"]
    exchange(x,"bmat","filtered")
    tab(data.frame(raw=n.raw,blacklisted=length(black),before_coverage=before.coverage,
        retained=ncol(x@bmat),cells=nrow(x@bmat),nonzero=nnzero(x@bmat),stored=length(x@bmat@x),cutoff=cutoff),
        file.path(out,"filter-summary.tsv"))
    ref <- seq(1,nrow(x@bmat),by=2)
    qry <- seq(2,nrow(x@bmat),by=4)
    tab(data.frame(cell=x@barcode[ref]),file.path(out,"landmark-cells.tsv"))
    tab(data.frame(cell=x@barcode[qry]),file.path(out,"query-cells.tsv"))
    raw.jaccard <- getFromNamespace("runJaccard2","SnapATAC")
    for (kind in c("full","rectangular")) {
        i <- if(kind=="full") seq_len(nrow(x@bmat)) else qry
        j <- if(kind=="full") seq_len(nrow(x@bmat)) else ref
        similarity <- raw.jaccard(x[i,],x[j,],input.mat="bmat")
        m <- similarity@jmat@jmat
        colnames(m) <- x@barcode[j]
        tab(data.frame(cell=x@barcode[i],m,check.names=FALSE),file.path(out,paste0("jaccard-",kind,".tsv")))
        tab(data.frame(axis=c(rep("query",length(i)),rep("reference",length(j))),
            cell=x@barcode[c(i,j)],p=c(similarity@jmat@p1,similarity@jmat@p2)),file.path(out,paste0("coverage-",kind,".tsv")))
    }
    for(kind in c("full","extension")){
        dest <- file.path(out,kind);dir.create(dest)
        set.seed(17)
        i <- if(kind=="full") seq_len(nrow(x@bmat)) else ref
        training <- runDiffusionMaps(x[i,],input.mat="bmat",num.eigs=8)
        dm <- matrix(NA_real_,nrow(x@bmat),8)
        dm[i,] <- training@smat@dmat
        rest <- setdiff(seq_len(nrow(x@bmat)),i)
        if(length(rest)){
            for(batch in split(rest,ceiling(seq_along(rest)/48))) {
                query <- runDiffusionMapsExtension(training,x[batch,],input.mat="bmat")
                dm[batch,] <- query@smat@dmat
            }
        }
        tab(data.frame(cell=x@barcode,dm),file.path(dest,"diffusion.tsv"))
        tab(data.frame(component=1:8,eigenvalue=training@smat@sdev),file.path(dest,"eigenvalues.tsv"))
        tab(data.frame(term=c("intercept","expected","expected_squared"),coefficient=training@regModel),file.path(dest,"regression.tsv"))
        plot.object <- x
        plot.object@smat <- training@smat
        plot.object@smat@dmat <- dm
        plot.object <- runKNN(plot.object,eigs.dims=1:8,k=10,save.knn=FALSE)
        e <- Matrix::summary(plot.object@graph@mat)
        tab(data.frame(cell=x@barcode[e$i],neighbor=x@barcode[e$j],weight=e$x),file.path(dest,"neighbors.tsv"))
        plot.object <- runViz(plot.object,eigs.dims=1:8,method="umap",seed.use=17,tmp.folder=tempdir())
        tab(data.frame(cell=x@barcode,plot.object@umap),file.path(dest,"umap.tsv"))
    }
}
writeLines(capture.output(sessionInfo()),file.path(out,"session-info.txt"))
