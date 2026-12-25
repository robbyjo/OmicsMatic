# SPDX-License-Identifier: GPL-3.0-or-later
# Generate independent controls for projection, anchor discovery and TransferData.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L || !dir.create(args[1L])) stop("Usage: Rscript project.R NEW_DIR")
root <- args[1L]
script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
source(file.path(dirname(script),"export.R"))
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat")=="5.6.0")
options(digits=17)
read <- function(dir,f) read.delim(file.path(dir,paste0(f,".tsv")),check.names=FALSE,
                                  colClasses="character",na.strings=NULL,quote="\"")
num <- function(x) {
  y <- as.matrix(x)
  storage.mode(y) <- "double"
  stopifnot(all(is.finite(y)))
  y
}
source(file.path(dirname(script),"export_projection.R"))
options(Seurat.object.assay.version="v5", warn=1)
simulate <- function(sizes, seed) {
  set.seed(seed)
  g <- 128L
  n <- sum(sizes)
  y <- matrix(rpois(g * n, runif(g, .3, 5)), nrow = g,
              dimnames = list(paste0("G", seq_len(g)), paste0("C", seq_len(n))))
  batch <- rep(seq_along(sizes), times = sizes)
  for (i in seq_along(sizes)) {
    shifted <- (i - 1L) * 10L + seq_len(10L)
    y[shifted, batch == i] <- y[shifted, batch == i] + 1L
  }
  y
}


compare <- function(tag,ref,qry,labels,features,method,dims,ka=4L,ks=12L,kw=14L,sd=1,
                    l2=TRUE,approx=TRUE,saved=FALSE,cmp="gt",cut=.5) {
  set.seed(291)
  normalization <- if (method=="log") "LogNormalize" else "SCT"
  prep <- if (method=="log") ScaleData(ref,features=features,verbose=FALSE) else ref
  prep <- RunPCA(prep,npcs=max(dims)+2L,features=features,approx=approx,verbose=FALSE)
  L <- Loadings(prep[["pca"]])
  stopifnot(identical(rownames(L),features))
  if (saved) ref <- prep
  reduction <- if (saved) "pca" else NULL
  export_projection(ref,qry,features,file.path(root,tag),method,reduction)
  a <- FindTransferAnchors(reference=ref,query=qry,features=features,dims=dims,
      reference.reduction=reduction,normalization.method=normalization,
      recompute.residuals=method=="model", npcs=max(dims)+2L,approx.pca=approx,
      k.anchor=ka,k.score=ks,l2.norm=l2,nn.method="rann",verbose=FALSE)
  vals <- as.matrix(LayerData(ref,layer="data")[features[1:6],,drop=FALSE])
  labels <- setNames(labels,colnames(ref))
  input <- file.path(root,paste0(tag,"-input"))
  export_seurat_transfer(a,labels,input,values=vals,k.weight=kw)
  in.files <- list.files(input,full.names=TRUE)
  initial <- tools::md5sum(in.files)
  transfer <- function(data,only=FALSE)
    TransferData(anchorset=a,refdata=data,k.weight=kw,sd.weight=sd,
                 only.weights=only,verbose=FALSE)
  W <- as.matrix(transfer(labels,TRUE))
  pred <- transfer(labels)
  continuous <- t(as.matrix(LayerData(transfer(vals),layer="data")))
  ids <- colnames(qry)
  classes <- unique(labels[!is.na(labels)])
  expected <- pred[,1L+seq_along(classes),drop=FALSE]
  stopifnot(all(is.finite(W)),max(abs(colSums(W)-1))<1e-12,
            identical(rownames(pred),ids),identical(rownames(continuous),ids))
  missing.weight <- colSums(W[is.na(labels[a@anchors[,"cell1"]]),,drop=FALSE])
  original <- read(input,"anchors")
  original.nn <- read(input,"neighbors")
  # Separate full search from Annoy's approximate candidate set. Use RANN
  # independently and Seurat's original sparse weight kernel on those ranks.
  embedding <- Embeddings(a@object.list[[1]],"pcaproject")[a@query.cells,,drop=FALSE]
  endpoints <- unique(a@anchors[,"cell2"])
  full <- RANN::nn2(embedding[endpoints,,drop=FALSE],embedding,k=kw,eps=0)
  exhaustive <- as.matrix(Seurat:::FindWeightsC(
    cells2=seq_along(ids)-1L,distances=1-full$nn.dists/full$nn.dists[,kw],
    anchor_cells2=ids[endpoints],integration_matrix_rownames=ids[a@anchors[,"cell2"]],
    cell_index=full$nn.idx,anchor_score=a@anchors[,"score"],min_dist=0,sd=sd,
    display_progress=FALSE,nthreads=1L))
  indicator <- vapply(classes,function(c) as.numeric(!is.na(labels) & labels==c),numeric(ncol(ref)))
  full.scores <- t(exhaustive) %*% indicator[a@anchors[,"cell1"],,drop=FALSE]
  full.values <- t(exhaustive) %*% t(vals[,a@anchors[,"cell1"],drop=FALSE])
  full.missing <- colSums(exhaustive[is.na(labels[a@anchors[,"cell1"]]),,drop=FALSE])

  stopifnot(identical(initial,tools::md5sum(in.files)))
  result <- list(tag=tag,reference=ncol(ref),query=ncol(qry),features=length(features),
        method=method,pca=if (saved) "saved" else if (approx) "gram" else "exact",
        dims=dims,ka=ka,ks=ks,kw=kw,sd=sd,l2=l2,cmp=cmp,cut=cut,classes=unname(classes),
        anchors=nrow(W),values=colnames(continuous),loadings=unname(L[,dims,drop=FALSE]),
        full=list(weights=unname(exhaustive),scores=unname(full.scores),
            values=unname(full.values),missing=unname(full.missing),
            neighbors=matrix(ids[endpoints[full$nn.idx]],nrow=length(ids)),
            distances=unname(full$nn.dists)),
        original=list(weights=unname(W),scores=unname(num(expected)),values=unname(continuous),
            missing=unname(missing.weight),pred=as.character(pred$predicted.id)))
  jsonlite::write_json(result,file.path(root,tag,"control.json"),auto_unbox=TRUE,
                       digits=17,pretty=FALSE,na="string")
  cat(tag,ncol(ref),ncol(qry),length(features),nrow(W),"anchors\n")
}
set.seed(291)
d <- LayerData(pbmc_small,assay="RNA",layer="counts")
ix <- sample(seq_len(ncol(d)),48L)
logdata <- function(m) NormalizeData(CreateSeuratObject(counts=m),verbose=FALSE)
pbref <- logdata(d[,ix])
pbqry <- logdata(d[,-ix])
markers <- rownames(d)[Matrix::rowSums(d[,ix]>0)>2 & Matrix::rowSums(d[,-ix]>0)>1]
compare("pbmc",pbref,pbqry,as.character(Idents(pbmc_small))[ix],markers,"log",1:5,
        ka=5L,ks=10L,kw=10L,approx=FALSE,cmp="ge",cut=.7)
counts <- simulate(c(115L,78L,68L),741L)
idx <- seq_len(115L)
j <- 116:193
h <- 194:261
labels <- rep(c("Group Z","Group A","Group B","Group F"),length.out=length(idx))
labels[seq(3,115,9)] <- NA_character_
features <- rev(rownames(counts)[1:94])
r <- logdata(counts[,idx])
q <- logdata(counts[,j])
compare("log",r,q,labels,features,"log",2:9,l2=FALSE,sd=1.6)
compare("log-saved",r,q,labels,features,"log",c(1:3,5:9),saved=TRUE)
sct <- function(obj) SCTransform(obj, vst.flavor="v1", variable.features.n=65,
       return.only.var.genes=FALSE,verbose=FALSE)
joint <- sct(CreateSeuratObject(counts=counts))
r <- subset(joint,cells=colnames(joint)[idx])
q <- subset(joint,cells=colnames(joint)[j])
q2 <- subset(joint,cells=colnames(joint)[h])
compare("split",r,q,labels,features,"sct",1:20)
compare("split-second",r,q2,labels,features,"sct",1:20)
compare("sct-exact",r,q,labels,features,"sct",2:9,l2=FALSE,approx=FALSE)
compare("sct-saved",r,q,labels,features,"sct",2:9,saved=TRUE,approx=FALSE)
ref <- sct(CreateSeuratObject(counts=counts[,idx]))
query <- CreateSeuratObject(counts=counts[,j])
compare("recompute",ref,query,labels,features,"model",1:8)
compare("recompute-exact",ref,query,labels,features,"model",1:8,approx=FALSE,sd=1.6)
