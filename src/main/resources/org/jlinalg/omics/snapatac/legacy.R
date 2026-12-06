# SPDX-License-Identifier: GPL-3.0-or-later
# Transport for the original SnapATAC 1.0.0 functions.
args <- commandArgs(trailingOnly=TRUE)
op <- args[1]; out <- args[2]
args <- args[-c(1,2)]
opt <- setNames(as.list(args[seq(2,length(args),by=2)]), args[seq(1,length(args),by=2)])
arg <- function(key, default=NULL) if (is.null(opt[[key]])) default else opt[[key]]
missing_runtime <- function(message) { cat("SKIP3. ", message, "\n", sep="", file=stderr()); quit(status=3) }
if (!requireNamespace("SnapATAC", quietly=TRUE)) missing_runtime("Install SnapATAC 1.0.0 in this R environment and check its package dependencies.")
if (as.character(utils::packageVersion("SnapATAC"))!="1.0.0") missing_runtime("Select R with the original SnapATAC 1.0.0 package.")
suppressPackageStartupMessages(library(SnapATAC))
options(digits=17)
output <- function(name) file.path(out,name)
emit <- function(table,name) utils::write.table(table,output(name),quote=FALSE,sep="\t",row.names=FALSE,na="NA")
tab <- function(key) {
    x <- utils::read.delim(arg(key),check.names=FALSE,stringsAsFactors=FALSE,colClasses="character",
                          na.strings=character(),quote="",comment.char="",blank.lines.skip=FALSE)
    if (anyDuplicated(names(x))) stop("Duplicated input headings in --",key)
    x
}
ids <- function(key) {
    x <- tab(key)
    if (!identical(names(x),"cell") || !nrow(x) || anyNA(x$cell) || any(!nzchar(x$cell)) || anyDuplicated(x$cell))
        stop("Expected a unique cell column for --",key)
    x$cell
}
wanted <- function(key,axis) {
    index <- match(ids(key),axis)
    if(anyNA(index)) stop("Unknown cell in --",key)
    index
}
ranges <- function(x,key) {
    if(!identical(names(x),c(key,"chromosome","start","end","strand")) || !nrow(x) ||
       anyDuplicated(x[[key]]) || any(!nzchar(x[[key]])) || any(!nzchar(x$chromosome)) ||
       any(!x$strand %in% c("+","-","*")) || any(!grepl(if(key=="gene") "^-?[0-9]+$" else "^[0-9]+$",x$start)) || any(!grepl(if(key=="gene") "^-?[0-9]+$" else "^[0-9]+$",x$end)))
        stop("Malformed or duplicate ",key," range")
    start <- as.integer(x$start); end <- as.integer(x$end)
    if(anyNA(start) || anyNA(end) || any(end<start) || key!="gene" && any(start<1)) stop("Invalid 1-based ",key," interval")
    gr <- GenomicRanges::GRanges(x$chromosome,IRanges::IRanges(start,end),strand=x$strand)
    names(gr) <- x[[key]]; gr
}
to_csc <- function(m) methods::as(methods::as(methods::as(m,"dMatrix"),"generalMatrix"),"CsparseMatrix")
load_exchange <- function() {
    feature <- tab("features")
    gr <- ranges(feature,"feature"); cell <- ids("cells")
    fh <- if(endsWith(arg("matrix"),".gz")) gzfile(arg("matrix"),"rt") else file(arg("matrix"),"rt")
    on.exit(close(fh))
    m <- to_csc(Matrix::readMM(fh))
    if(!all(dim(m)==c(length(gr),length(cell))) || any(!is.finite(m@x) | m@x<0 | m@x>1) || op=="diffusion" && any(m@x!=0 & m@x!=1)) stop("Check feature and cell axes and input values. Diffusion requires binary accessibility; predictGenePeakPair admits values in [0,1].")
    m <- to_csc(Matrix::t(m));dimnames(m) <- list(cell,feature$feature)
    list(cells=cell,features=feature,gr=gr,m=m)
}
object <- function(data,i,slot.name) {
    x <- SnapATAC::newSnap()
    x@barcode <- data$cells[i]
    x@sample <- rep("sample",length(i))
    x@metaData <- data.frame(row.names=x@barcode)
    if(slot.name=="bmat"){x@bmat <- data$m[i,,drop=FALSE];x@feature <- data$gr}
    else {x@pmat <- data$m[i,,drop=FALSE];x@peak <- data$gr}
    x
}
embedding <- function(x,name,cell) {
    if(nrow(x)!=length(cell) || any(!is.finite(x)))stop("Invalid embedding in ",name)
    emit(data.frame(cell=cell,as.matrix(x),check.names=FALSE),name)
}
extract <- function() {
    slot.name <- arg("slot","bmat")
    x <- if (!is.null(arg("snap-file"))) {
        s <- SnapATAC::createSnap(file=arg("snap-file"),sample=arg("sample","sample"))
        if(!is.null(arg("select-cells")))s <- s[wanted("select-cells",s@barcode),]
        if(slot.name=="bmat")SnapATAC::addBmatToSnap(s,bin.size=as.integer(arg("bin-size","5000")))
        else SnapATAC::addPmatToSnap(s)
    } else {
        s <- if(!is.null(arg("snap-rds"))) readRDS(arg("snap-rds")) else {
            e <- new.env(parent=emptyenv()); names <- load(arg("snap-rdata"),envir=e)
            if(is.null(arg("object-name"))) {
                names <- names[vapply(names,function(n)methods::is(e[[n]],"snap"),logical(1))]
                if(length(names)!=1)stop("Specify --object-name for an RData file with multiple or no snap objects.")
                e[[names[1]]]
            } else e[[arg("object-name")]]
        }
        if(!methods::is(s,"snap"))stop("The selected R object must inherit from snap.")
        if(!is.null(arg("select-cells")))s <- s[wanted("select-cells",s@barcode),]
        s
    }
    m <- methods::slot(x,slot.name);gr <- if(slot.name=="bmat") x@feature else x@peak
    if(!nrow(m)||!ncol(m)||ncol(m)!=length(gr)||nrow(m)!=length(x@barcode)||anyDuplicated(x@barcode))
        stop("The chosen snap matrix needs populated ranges and unique cell IDs. Check its slot and bin resolution.")
    feature <- names(gr)
    if(is.null(feature) || anyNA(feature) || any(!nzchar(feature)))feature <- paste0(as.character(GenomicRanges::seqnames(gr)),":",IRanges::start(gr),"-",IRanges::end(gr))
    if(anyDuplicated(feature))stop("Duplicated feature labels in the original snap object.")
    Matrix::writeMM(Matrix::t(m),output("matrix.mtx"))
    emit(data.frame(feature=feature,chromosome=as.character(GenomicRanges::seqnames(gr)),start=IRanges::start(gr),end=IRanges::end(gr),strand=as.character(GenomicRanges::strand(gr))),"features.tsv")
    emit(data.frame(cell=x@barcode),"cells.tsv")
}
diffusion <- function(data) {
    n <- length(data$cells); eigs <- as.integer(arg("eigs","20"));seed <- as.integer(arg("seed","10"));set.seed(seed)
    ref <- if(is.null(arg("landmarks")))seq_len(n) else wanted("landmarks",data$cells)
    if(length(ref)<=eigs+1)stop("Landmark population must exceed --eigs + 1.")
    x <- object(data,ref,"bmat")
    x <- SnapATAC::runDiffusionMaps(x,input.mat="bmat",num.eigs=eigs)
    dm <- matrix(NA_real_,n,eigs);dm[ref,] <- x@smat@dmat
    query <- setdiff(seq_len(n),ref)
    if(length(query)) {
        batch <- as.integer(arg("query-chunk","1000"))
        for(i in split(query,ceiling(seq_along(query)/batch))) {
            y <- SnapATAC::runDiffusionMapsExtension(x,object(data,i,"bmat"),input.mat="bmat")
            dm[i,] <- y@smat@dmat
        }
    }
    colnames(dm) <- paste0("DC",seq_len(eigs))
    embedding(dm,"diffusion.tsv",data$cells)
    emit(data.frame(component=seq_len(eigs),eigenvalue=x@smat@sdev),"eigenvalues.tsv")
    emit(data.frame(term=c("intercept","expected","expected_squared"),coefficient=x@regModel),"regression.tsv")
    emit(data.frame(cell=data$cells[ref]),"landmarks.tsv")
    if(!is.null(arg("neighbors")) || !is.null(arg("umap-dims"))) {
        z <- object(data,seq_len(n),"bmat");z@smat <- x@smat;z@smat@dmat <- dm
        if(!is.null(arg("neighbors"))) {
            dims <- as.integer(arg("knn-dims",as.character(eigs)))
            if(dims>eigs)stop("--knn-dims exceeds --eigs.")
            z <- SnapATAC::runKNN(z,eigs.dims=seq_len(dims),k=as.integer(arg("neighbors")),save.knn=FALSE)
            edges <- Matrix::summary(z@graph@mat)
            emit(data.frame(cell=data$cells[edges$i],neighbor=data$cells[edges$j],weight=edges$x),"neighbors.tsv")
        }
        if(!is.null(arg("umap-dims"))) {
            if(!requireNamespace("umap",quietly=TRUE)) missing_runtime("Install the R umap package used by SnapATAC::runViz.")
            dims <- as.integer(arg("umap-dims"));if(dims>eigs)stop("--umap-dims exceeds --eigs.")
            z <- SnapATAC::runViz(z,eigs.dims=seq_len(dims),method="umap",seed.use=seed,tmp.folder=tempdir())
            embedding(z@umap,"umap.tsv",data$cells)
        }
    }
}
links <- function(data) {
    expr <- tab("expression");windows <- tab("windows");gr <- ranges(windows,"gene")
    if(names(expr)[1]!="cell" || anyDuplicated(expr$cell) || !setequal(expr$cell,data$cells) || !all(windows$gene %in% names(expr)[-1]))
        stop("Expression must contain one row per supplied cell and a column for every requested gene.")
    expr <- expr[match(data$cells,expr$cell),windows$gene,drop=FALSE]
    numeric.column <- function(v) {
        n <- suppressWarnings(as.numeric(v))
        if(any(is.na(n) & !v %in% c("NA","NaN","")) || any(is.infinite(n)))stop("Invalid gene expression value.")
        n
    }
    exp.mat <- do.call(cbind,lapply(expr,numeric.column));dimnames(exp.mat) <- list(data$cells,windows$gene)
    x <- object(data,seq_along(data$cells),"pmat");x@gmat <- Matrix::Matrix(exp.mat,sparse=TRUE)
    parts <- lapply(seq_len(nrow(windows)),function(i){
        gene <- windows$gene[i]
        hit <- SnapATAC::predictGenePeakPair(x,input.mat="pmat",gene.name=gene,gene.loci=gr[i],do.par=FALSE)
        data.frame(gene=gene,feature=names(hit),chromosome=as.character(GenomicRanges::seqnames(hit)),
                   start=IRanges::start(hit),end=IRanges::end(hit),strand=as.character(GenomicRanges::strand(hit)),
                   beta=hit$beta,stde=hit$stde,zvalue=hit$zvalue,Pval=hit$Pval,logPval=hit$logPval)
    })
    emit(do.call(rbind,parts),"links.tsv")
}
withCallingHandlers({
    if(op=="extract")extract() else if(op=="diffusion")diffusion(load_exchange()) else if(op=="links-r")links(load_exchange()) else stop("Unknown operation.")
},warning=function(w)cat(conditionMessage(w),"\n",file=output("R-warnings.txt"),append=TRUE))
writeLines(capture.output(sessionInfo()),output("R-session.txt"))
