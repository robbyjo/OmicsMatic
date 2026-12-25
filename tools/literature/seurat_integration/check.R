# SPDX-License-Identifier: GPL-3.0-or-later
# Independent two-object references. R receives no Java-generated inputs.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("Usage: Rscript check.R JAVA JAR NEW_DIR")
java <- args[1]
jar <- normalizePath(args[2],mustWork=TRUE)
root <- args[3]
if (!dir.create(root,recursive=FALSE)) stop("Choose a new comparison directory")
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat")=="5.6.0",packageVersion("SeuratObject")=="5.4.0")
options(digits=17)
read <- function(dir,f) read.delim(file.path(dir,paste0(f,".tsv")),check.names=FALSE,
                                  colClasses="character",na.strings=NULL,quote="\"")
num <- function(x) {
  y <- as.matrix(x)
  storage.mode(y) <- "double"
  stopifnot(all(is.finite(y)))
  y
}
fmt <- function(x) sprintf("%.17g",x)
compare <- function(tag,counts,idx,d,ka,ks,kw,sd,l2) {
  set.seed(291)
  genes <- rownames(counts)
  features <- genes[Matrix::rowSums(counts[,idx]>0)>2 & Matrix::rowSums(counts[,-idx]>0)>1]
  prepare <- function(x) {
    obj <- NormalizeData(CreateSeuratObject(counts=x),verbose=FALSE)
    obj <- ScaleData(obj,features=features,verbose=FALSE)
    RunPCA(obj,features=features,npcs=d,approx=FALSE,verbose=FALSE)
  }
  ref <- prepare(counts[,idx])
  qry <- prepare(counts[,-idx])
  a <- FindIntegrationAnchors(object.list=list(ref,qry),reduction="rpca",
      anchor.features=features,dims=seq_len(d),k.anchor=ka,k.score=ks,
      nn.method="rann",l2.norm=l2,verbose=FALSE)
  x <- t(as.matrix(LayerData(ref,layer="data")[genes,]))
  y <- t(as.matrix(LayerData(qry,layer="data")[genes,]))
  ids <- rownames(y)
  pc <- Embeddings(qry,"pca")
  pairs <- a@anchors[a@anchors[,"dataset1"]==1 & a@anchors[,"dataset2"]==2,]
  i <- pairs[,"cell1"]
  j <- pairs[,"cell2"]
  score <- pairs[,"score"]
  stopifnot(all(i %in% seq_len(nrow(x))),all(j %in% seq_len(nrow(y))),all(is.finite(score)))
  integrated <- IntegrateData(anchorset=a,features.to.integrate=genes,
      dims=seq_len(d),k.weight=kw,sd.weight=sd,weight.reduction=qry[["pca"]],
      preserve.order=TRUE,sample.tree=matrix(c(-1L,-2L),nrow=1),verbose=FALSE)
  orig <- t(as.matrix(LayerData(integrated,assay="integrated",layer="data")[genes,]))
  stopifnot(max(abs(orig[rownames(x),]-x))==0)
  ep <- unique(j)
  endpoint <- pc[ep,,drop=FALSE]
  ann <- Seurat:::NNHelper(data=endpoint,query=pc,k=kw,method="annoy",n.trees=50,eps=0)
  full <- RANN::nn2(endpoint,pc,k=kw,eps=0)
  differences <- Matrix::Matrix(y[j,]-x[i,],sparse=TRUE)
  reference <- function(ranks,distances) {
    w <- Seurat:::FindWeightsC(cells2=seq_along(ids)-1L,
        distances=1-distances/distances[,kw],anchor_cells2=ids[ep],
        integration_matrix_rownames=ids[j],cell_index=ranks,anchor_score=score,
        min_dist=0,sd=sd,display_progress=FALSE,nthreads=1L)
    corrected <- Seurat:::IntegrateDataC(integration_matrix=differences,weights=w,
        expression_cells2=Matrix::Matrix(y,sparse=TRUE))
    stopifnot(max(abs(Matrix::colSums(w)-1))<1e-12)
    list(w=as.matrix(w),corrected=as.matrix(corrected),hits=ids[ep[as.vector(t(ranks))]],
         distance=as.vector(t(distances)))
  }
  exact <- reference(full$nn.idx,full$nn.dists)
  replay <- reference(Indices(ann),Distances(ann))
  ann.error <- max(abs(orig[ids,]-replay$corrected))
  stopifnot(ann.error<1e-12)
  input <- file.path(root,paste0(tag,"-input"))
  stopifnot(dir.create(input))
  file <- function(name) file.path(input,paste0(name,".tsv"))
  emit <- function(key,z) write.table(z,file(key),sep="\t",quote=FALSE,row.names=FALSE)
  matrix.tsv <- function(key,z) {
    values <- matrix(fmt(z),nrow=nrow(z),dimnames=dimnames(z))
    emit(key,data.frame(cell=rownames(z),values,check.names=FALSE))
  }
  matrix.tsv("reference",x)
  matrix.tsv("query",y)
  matrix.tsv("pcs",pc)
  emit("features",data.frame(feature=features,rank=seq_along(features)))
  emit("anchors",data.frame(reference_cell=rownames(x)[i],query_cell=ids[j],score=fmt(score)))
  emit("neighbors",data.frame(cell=rep(ids,each=kw),rank=seq_len(kw),
       anchor_query=replay$hits,distance=fmt(replay$distance)))
  files <- list.files(input,full.names=TRUE)
  old <- tools::md5sum(files)
  check <- function(mode) {
    target <- if (mode=="replay") replay else exact
    dest <- file.path(root,paste(tag,mode,sep="-"))
    opts <- c("-jar",jar,"seurat-groups","integrate","--no-log","--no-config",
              "--query",file("query"),"--reference",file("reference"),
              "--k-weight",kw,"--sd-weight",sd,"--out",dest)
    if (mode=="discover") {
      opts <- c(opts,"--features",file("features"),"--dims",d,
                "--k-anchor",ka,"--k-score",ks,"--l2",if(l2) "true" else "false")
    } else {
      opts <- c(opts,"--anchors",file("anchors"),"--weight-space",file("pcs"),
                "--neighbors",file("neighbors"))
    }
    status <- system2(java,shQuote(opts),stdout=TRUE,stderr=TRUE)
    if (!is.null(attr(status,"status"))) stop(paste(status,collapse="\n"))
    z <- read(dest,"integrated")
    delta <- read(dest,"corrections")
    pa <- read(dest,"anchors")
    nn <- read(dest,"neighbors")
    w <- read(dest,"weights")
    sp <- read(dest,"weight-space")
    stopifnot(identical(names(z),c("cell",genes)),identical(names(delta),names(z)),
      identical(z$cell,c(rownames(x),ids)),identical(delta$cell,ids),identical(sp$cell,ids),
      identical(pa$reference_cell,rownames(x)[i]),identical(pa$query_cell,ids[j]),
      identical(nn$cell,rep(ids,each=kw)),identical(nn$anchor_query,target$hits),
      identical(as.integer(nn$rank),rep(seq_len(kw),length(ids))))
    if (mode=="discover") stopifnot(identical(read(dest,"features")$feature,features))
    actual <- matrix(0,nrow=length(i),ncol=length(ids))
    coords <- cbind(as.integer(w$anchor),match(w$cell,ids))
    stopifnot(!anyNA(coords),all(coords>0),!anyDuplicated(data.frame(coords)),
              all(as.numeric(w$weight)>0))
    actual[coords] <- as.numeric(w$weight)
    values <- num(z[,-1])
    # A sign reversal of an entire component leaves Euclidean distances unchanged.
    pcs <- num(sp[,-1])
    signs <- sign(colSums(pc*pcs))
    pc.err <- max(abs(pc-sweep(pcs,2,signs,"*")))
    ref.err <- max(abs(values[seq_len(nrow(x)),]-x))
    weight.err <- max(abs(actual-target$w))
    query.err <- max(abs(values[-seq_len(nrow(x)),]-target$corrected))
    delta.err <- max(abs(num(delta[,-1])-(y-target$corrected)))
    score.err <- max(abs(as.numeric(pa$score)-score))
    dist.err <- max(abs(as.numeric(nn$distance)-target$distance))
    default.err <- max(abs(orig[ids,]-values[-seq_len(nrow(x)),]))
    tol <- if (mode=="replay") 1e-12 else 2e-5
    stopifnot(ref.err<1e-14,score.err<1e-12,pc.err<1e-9,dist.err<tol,
              max(abs(colSums(actual)-1))<1e-12,weight.err<tol,query.err<tol,delta.err<tol,
              mode!="replay" || default.err<tol)
    data.frame(control=tag,mode=mode,reference=nrow(x),query=nrow(y),genes=length(genes),
        anchor_features=length(features),dims=d,l2=l2,k_anchor=ka,k_score=ks,k_weight=kw,sd_weight=sd,
        ordered_pairs=length(i),anchored_cells=length(ep),ranked_hits=nrow(nn),positive_weights=nrow(w),
        score_max_error=score.err,sign_aligned_pc_max_error=pc.err,distance_max_error=dist.err,
        weight_max_error=weight.err,reference_max_error=ref.err,correction_max_error=delta.err,
        corrected_max_error=query.err,max_vs_IntegrateData=default.err,
        annoy_vs_rann_rank_differences=sum(exact$hits!=replay$hits),
        annoy_reconstruction_error=ann.error)
  }
  rows <- rbind(check("discover"),check("replay"))
  stopifnot(identical(old,tools::md5sum(files)))
  rows
}
set.seed(291)
counts <- LayerData(pbmc_small,assay="RNA",layer="counts")
pb <- compare("pbmc",counts,sample(seq_len(ncol(counts)),48),6L,5L,10L,10L,1,TRUE)
set.seed(1934)
m <- matrix(rpois(180*192,runif(180,0.2,4)),nrow=180,
            dimnames=list(paste0("G",1:180),paste0("C",1:192)))
m[1:20,111:192] <- m[1:20,111:192]+2L
sim <- compare("shift",m,1:110,12L,5L,19L,15L,1.4,TRUE)
raw <- compare("raw",m,1:110,8L,6L,15L,15L,0.7,FALSE)
results <- rbind(pb,sim,raw)
write.table(results,file.path(root,"checks.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(results[,c("control","mode","ordered_pairs","corrected_max_error","max_vs_IntegrateData")])
