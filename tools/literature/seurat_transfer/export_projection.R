# SPDX-License-Identifier: GPL-3.0-or-later
# Export a prepared panel for Java. Supply the same reference, query and layers used for transfer.
export_projection <- function(reference, query, features, out, method=c("sct","log","model"),
                              reference.reduction=NULL) {
  method <- match.arg(method)
  stopifnot(packageVersion("Seurat") == "5.6.0", !file.exists(out),
            length(features)>1, !anyDuplicated(features), !anyNA(features))
  check.names <- function(x) stopifnot(!anyNA(x), !anyDuplicated(x), all(nzchar(x)), all(trimws(x)==x))
  check.names(features)
  check.names(colnames(reference))
  check.names(colnames(query))
  r <- SeuratObject::LayerData(reference, layer=if (method=="log") "data" else "scale.data")
  q <- SeuratObject::LayerData(query, layer=switch(method, log="data", sct="scale.data", model="counts"))
  stopifnot(all(features %in% rownames(r)), all(features %in% rownames(q)),
            identical(colnames(reference),colnames(r)), identical(colnames(query),colnames(q)))
  stopifnot(dir.create(out))
  tab <- function(name, x) {
    for (i in seq_along(x)) if (is.numeric(x[[i]])) x[[i]] <- sprintf("%.17g", x[[i]])
    write.table(x, file.path(out,paste0(name,".tsv")), sep="\t", quote=TRUE, row.names=FALSE,
                qmethod="double", fileEncoding="UTF-8")
  }
  panel <- function(x) data.frame(cell=colnames(x), t(as.matrix(x[features,,drop=FALSE])), check.names=FALSE)
  tab("features", data.frame(feature=features))
  tab("reference", panel(r))
  tab("query", panel(q))
  if (!is.null(reference.reduction)) {
    pc <- SeuratObject::Embeddings(reference[[reference.reduction]])
    L <- SeuratObject::Loadings(reference[[reference.reduction]])
    stopifnot(identical(rownames(pc),colnames(r)), identical(rownames(L),features),
              identical(colnames(pc),colnames(L)))
    tab("reference-pcs",data.frame(cell=rownames(pc),pc,check.names=FALSE))
    tab("loadings",data.frame(feature=features,L,check.names=FALSE))
  }
  if (method=="model") {
    models <- reference[[SeuratObject::DefaultAssay(reference)]]@SCTModel.list
    stopifnot(length(models)==1L)
    v <- Seurat:::SCTModel_to_vst(SCTModel=models[[1]])
    p <- v$model_pars_fit[features,,drop=FALSE]
    stopifnot(setequal(colnames(p),c("theta","(Intercept)","log_umi")))
    clip <- v$arguments$sct.clip.range
    tab("model",data.frame(feature=features,theta=p[,"theta"],intercept=p[,"(Intercept)"],
          log_umi=p[,"log_umi"],residual_mean=v$gene_attr[features,"residual_mean"],
          min_variance=v$arguments$min_variance,clip_min=min(clip),clip_max=max(clip)))
    totals <- Matrix::colSums(q)
    depth.field <- paste0("nCount_",SeuratObject::DefaultAssay(query))
    if (depth.field %in% colnames(query[[]])) totals <- query[[]][,depth.field]
    tab("depths",data.frame(cell=colnames(q),umi=totals))
  }
  invisible(out)
}
