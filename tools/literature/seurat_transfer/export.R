# SPDX-License-Identifier: GPL-3.0-or-later
# Export ordinary single-layer PCA transfer inputs for seurat-groups transfer.
# Use a named reference label vector and optional feature-by-reference matrix.
export_seurat_transfer <- function(anchors, labels, out, values=NULL, k.weight=50L,
                                   n.trees=50L, save.neighbors=TRUE) {
  if (!requireNamespace("Seurat", quietly=TRUE) || packageVersion("Seurat") != "5.6.0")
    stop("Use Seurat 5.6.0 to export this profile")
  stopifnot(inherits(anchors,"TransferAnchorSet"), length(anchors@object.list)==1L,
            !file.exists(out), is.character(labels) || is.factor(labels))
  valid <- function(x) {
    if (!length(x) || anyNA(x) || any(!nzchar(x)) || any(trimws(x)!=x) ||
        any(grepl("[[:cntrl:]]",x))) stop("Check for empty, padded or invalid identifiers")
    x
  }
  ref <- valid(sub("_reference$","",anchors@reference.cells))
  qry <- valid(sub("_query$","",anchors@query.cells))
  stopifnot(!anyDuplicated(ref), !anyDuplicated(qry),
            identical(names(labels),ref), !any(labels=="NA",na.rm=TRUE))
  valid(as.character(labels[!is.na(labels)]))
  a <- anchors@anchors
  coord <- SeuratObject::Embeddings(anchors@object.list[[1]][["pcaproject"]])
  stopifnot(ncol(coord)>=2, all(is.finite(coord)), !anyDuplicated(rownames(coord)),
            all(c(anchors@reference.cells,anchors@query.cells) %in% rownames(coord)),
            all(is.finite(a)), all(a[,"score"]>=0 & a[,"score"]<=1))
  format.numeric <- function(x) sprintf("%.17g",x)
  # Quoted identifiers preserve punctuation and embedded quote characters.
  table.out <- function(file,df) {
    for (i in seq_along(df)) if (is.numeric(df[[i]])) df[[i]] <- format.numeric(df[[i]])
    write.table(df,file.path(out,paste0(file,".tsv")),sep="\t",quote=TRUE,na="NA",
                row.names=FALSE,qmethod="double",fileEncoding="UTF-8")
  }
  matrix.out <- function(file,cells,x) {
    stopifnot(is.numeric(x),all(is.finite(x)),!anyDuplicated(valid(colnames(x))),
              !("cell" %in% colnames(x)))
    table.out(file,data.frame(cell=cells,x,check.names=FALSE))
  }
  if (!is.null(values)) {
    stopifnot(identical(colnames(values),ref),nrow(values)>0L)
    valid(rownames(values))
  }
  if (!dir.create(out,recursive=FALSE)) stop("Choose a fresh output directory")
  x <- coord[anchors@query.cells,,drop=FALSE]
  matrix.out("reference",ref,coord[anchors@reference.cells,,drop=FALSE])
  matrix.out("query",qry,x)
  table.out("labels",data.frame(cell=ref,label=as.character(labels)))
  if (!is.null(values)) matrix.out("values",ref,t(as.matrix(values)))
  table.out("anchors",data.frame(reference_cell=ref[a[,"cell1"]],
                                 query_cell=qry[a[,"cell2"]],score=a[,"score"]))
  if (save.neighbors) {
    ids <- unique(a[,"cell2"])
    stopifnot(k.weight>=2L,k.weight<=length(ids),k.weight==as.integer(k.weight))
    nn <- Seurat:::NNHelper(data=x[ids,,drop=FALSE],query=x,k=k.weight,method="annoy",
                           n.trees=n.trees,eps=0)
    table.out("neighbors",data.frame(cell=rep(qry,each=k.weight),
              rank=rep(seq_len(k.weight),length(qry)),
              anchor_query=qry[ids[as.vector(t(nn@nn.idx))]],distance=as.vector(t(nn@nn.dist))))
  }
  invisible(out)
}
