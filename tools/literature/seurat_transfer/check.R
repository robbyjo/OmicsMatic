# SPDX-License-Identifier: GPL-3.0-or-later
# Compare against the original Seurat functions, with no Java-produced inputs to R.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("Usage: Rscript check.R JAVA JAR NEW_DIR")
java <- args[1]
jar <- normalizePath(args[2],mustWork=TRUE)
root <- args[3]
if (!dir.create(root,recursive=FALSE)) stop("Choose a new comparison directory")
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
compare <- function(tag,counts,idx,labels,dims,ka,ks,kw,sd,l2,cmp,cut) {
  set.seed(291)
  ref <- NormalizeData(CreateSeuratObject(counts=counts[,idx]),verbose=FALSE)
  qry <- NormalizeData(CreateSeuratObject(counts=counts[,-idx]),verbose=FALSE)
  features <- rownames(counts)[Matrix::rowSums(counts[,idx]>0)>2 &
                               Matrix::rowSums(counts[,-idx]>0)>1]
  a <- FindTransferAnchors(reference=ref,query=qry,features=features,dims=dims,
          npcs=max(dims)+3,approx.pca=FALSE,k.anchor=ka,k.score=ks,l2.norm=l2,
          nn.method="rann",verbose=FALSE)
  vals <- as.matrix(LayerData(ref,layer="data")[features[1:6],])
  labels <- setNames(labels[idx],colnames(ref))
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
  check <- function(mode) {
    dest <- file.path(root,paste(tag,mode,sep="-"))
    file <- function(name) file.path(input,paste0(name,".tsv"))
    opts <- c("-jar",jar,"seurat-groups","transfer","--no-log","--no-config",
              "--query",file("query"),"--labels",file("labels"),"--values",file("values"),
              "--k-weight",kw,"--sd-weight",sd,"--minimum-score",cut,"--comparison",cmp,"--out",dest)
    if (mode=="discover") {
      opts <- c(opts,"--reference",file("reference"),"--k-anchor",ka,"--k-score",ks,
                "--l2",if(l2) "true" else "false")
    } else opts <- c(opts,"--anchors",file("anchors"))
    if (mode=="ranks") opts <- c(opts,"--neighbors",file("neighbors"))
    status <- system2(java,shQuote(opts),stdout=TRUE,stderr=TRUE)
    if (!is.null(attr(status,"status"))) stop(paste(status,collapse="\n"))
    pairs <- read(dest,"anchors")
    nn <- read(dest,"neighbors")
    w <- read(dest,"weights")
    votes <- read(dest,"scores")
    x <- read(dest,"predictions")
    v <- read(dest,"values")
    keep <- read(dest,"decisions")
    stopifnot(identical(pairs[,1:2],original[,1:2]),
              identical(nn[,1:2],original.nn[,1:2]),
              identical(votes$cell,rep(ids,each=length(classes))),
              identical(votes$label,rep(unname(classes),length(ids))),
              identical(x$cell,ids),identical(x$predicted_label,as.character(pred$predicted.id)),
              identical(v$cell,ids),identical(names(v)[-1],colnames(continuous)),
              identical(keep$cell,ids),identical(as.logical(keep$passes_score),
                  if (cmp=="gt") pred$prediction.score.max>cut else pred$prediction.score.max>=cut))
    column <- match(w$cell,ids)
    row <- as.integer(w$anchor)
    stopifnot(!anyNA(column),!anyNA(row),all(row>0 & row<=nrow(W)),!anyDuplicated(w[,1:2]))
    actual <- matrix(0,nrow(W),ncol(W))
    actual[cbind(row,column)] <- as.numeric(w$weight)
    dif <- c(anchor=max(abs(as.numeric(pairs$score)-a@anchors[,"score"])),
             distance=max(abs(as.numeric(nn$distance)-as.numeric(original.nn$distance))),
             weight=max(abs(actual-W)),
             class_score=max(abs(matrix(as.numeric(votes$score),nrow=length(ids),byrow=TRUE)-num(expected))),
             maximum=max(abs(as.numeric(x$max_score)-pred$prediction.score.max)),
             missing=max(abs(as.numeric(x$missing_weight)-missing.weight)),
             continuous=max(abs(num(v[,-1])-continuous)))
    print(list(tag=tag,mode=mode,max_abs=dif))
    stopifnot(all(is.finite(dif)),dif["anchor"]<1e-12)
    different <- which(nn$anchor_query!=original.nn$anchor_query)
    full.diff <- NULL
    if (mode=="ranks") {
      stopifnot(!length(different),max(dif)<1e-12)
    } else {
      stopifnot(identical(nn$anchor_query,ids[endpoints[as.vector(t(full$nn.idx))]]))
      full.diff <- c(distance=max(abs(as.numeric(nn$distance)-as.vector(t(full$nn.dists)))),
                     weight=max(abs(actual-exhaustive)),
                     class_score=max(abs(matrix(as.numeric(votes$score),nrow=length(ids),byrow=TRUE)-full.scores)),
                     maximum=max(abs(as.numeric(x$max_score)-apply(full.scores,1,max))),
                     missing=max(abs(as.numeric(x$missing_weight)-full.missing)),
                     continuous=max(abs(num(v[,-1])-full.values)))
      print(full.diff)
      stopifnot(all(is.finite(full.diff)),max(full.diff)<2e-5)
    }
    list(mode=mode,nonzero=nrow(w),max_abs=as.list(dif),labels_matched=nrow(x),
         full_search_max_abs=as.list(full.diff),different_annoy_ranks=length(different),
         queries_with_different_ranks=length(unique(nn$cell[different])),
         passing=sum(as.logical(keep$passes_score)))
  }
  modes <- lapply(c("ranks","supplied","discover"),check)
  stopifnot(identical(initial,tools::md5sum(in.files)))
  list(tag=tag,reference=ncol(ref),query=ncol(qry),features=length(features),
       dimensions=as.integer(dims),k_anchor=ka,k_score=ks,k_weight=kw,sd_weight=sd,
       l2=l2,anchors=nrow(W),distinct_query_anchors=length(unique(a@anchors[,"cell2"])),
       zero_score=sum(a@anchors[,"score"]==0),class_count=length(classes),missing_labels=sum(is.na(labels)),
       continuous_features=nrow(vals),comparison=cmp,cutoff=cut,modes=modes)
}
set.seed(291)
d <- LayerData(pbmc_small,layer="counts")
ix <- sample(seq_len(ncol(d)),48)
pbmc <- compare("pbmc_small",d,ix,as.character(Idents(pbmc_small)),1:5,5,10,10,1,TRUE,"ge",0.7)
set.seed(20261224)
m <- matrix(rpois(180*192,lambda=3),nrow=180,
            dimnames=list(paste0("feature",1:180),paste0("cell",1:192)))
lab <- rep(c("Group Z","Group A","Group B","Group F"),48)
lab[seq(3,192,by=9)] <- NA_character_
ix <- sample(seq_len(ncol(m)),110)
synth <- compare("simulated",m,ix,lab,2:9,4,16,17,1.6,FALSE,"gt",0.5)
jsonlite::write_json(list(status="PASS",R=as.character(getRversion()),
    packages=as.list(vapply(c("Seurat","SeuratObject","RcppAnnoy","RANN","Matrix"),
                            function(p) as.character(packageVersion(p)),"")),
    cases=list(pbmc,synth)),file.path(root,"comparison.json"),auto_unbox=TRUE,digits=17,pretty=TRUE)
