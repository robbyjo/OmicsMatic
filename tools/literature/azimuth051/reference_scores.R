# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Original source equation: Seurat6.0.1 R/integration.R TransferData.
# This primitive reference runs the source matrix operation, not an anchor fit.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, !dir.exists(args[[1]]))
dir.create(args[[1]])
out <- args[[1]]
stopifnot(requireNamespace("Matrix",quietly=TRUE),requireNamespace("jsonlite",quietly=TRUE))
set.seed(20261202L)
numbers <- function(x) if(length(x)) paste(sprintf("%.17g",x),collapse=",") else "[]"
integers <- function(x) if(length(x)) paste(as.integer(x),collapse=",") else "[]"
rows <- list();score.cells<-0L
emit <- function(id, classes, labels, weights) {
    weights<-as(weights,"dgCMatrix")
    onehot<-matrix(0,nrow=length(labels),ncol=classes)
    for(k in seq_len(classes))onehot[which(labels==k-1L),k]<-1
    # These are the original TransferData source operators, with explicit classes.
    expected<-as.matrix(Matrix::t(weights)%*%onehot)
    best<-apply(expected,1L,function(x)which.max(x)-1L)
    rows[[length(rows)+1L]]<<-c(id,classes,integers(labels),integers(weights@p),
        integers(weights@i),numbers(weights@x),numbers(as.vector(t(expected))),integers(best))
    score.cells<<-score.cells+length(expected)
}
manual<-Matrix::sparseMatrix(i=c(1,3,2,3,4,4),j=c(1,1,2,2,2,3),
    x=c(.2,.8,.25,.25,.5,1),dims=c(4,3))
emit("missing-label-mass-tie-and-unused-class",3L,c(0L,1L,0L,-1L),manual)
emit("zero-sparse-columns",4L,c(0L,1L,2L),Matrix::sparseMatrix(i=integer(),j=integer(),x=numeric(),dims=c(3,2)))
emit("source-overflow",2L,c(0L,0L),Matrix::sparseMatrix(i=1:2,j=c(1,1),x=c(1e308,1e308),dims=c(2,1)))
emit("no-implicit-renormalization",2L,c(0L,1L),Matrix::sparseMatrix(i=1:2,j=1:2,x=c(1.2,.4),dims=c(2,2)))
for(case in seq_len(128L)) {
    classes<-sample.int(8L,1L);anchors<-sample.int(50L,1L);cells<-sample(3:12,1L)
    labels<-sample(c(-1L,0:(classes-1L)),anchors,replace=TRUE)
    ii<-integer();jj<-integer();xx<-numeric()
    for(cell in seq_len(cells)) {
        n<-sample(0:anchors,1L)
        if(n) {
            selected<-sort(sample.int(anchors,n));w<-runif(n);w<-w/sum(w)
            ii<-c(ii,selected);jj<-c(jj,rep(cell,n));xx<-c(xx,w)
        }
    }
    emit(paste0("source-equation-",case),classes,labels,
        Matrix::sparseMatrix(i=ii,j=jj,x=xx,dims=c(anchors,cells)))
}
tab<-do.call(rbind,rows)
write.table(tab,file.path(out,"weighted-cases.tsv"),sep="\t",quote=FALSE,row.names=FALSE,
    col.names=c("case_id","class_count","anchor_classes","column_pointers","row_indices","weights","expected_query_major_scores","expected_first_maximum"))
which.cases<-list(c(0,0),c(NaN,0),c(NA_real_,NaN),c(-Inf,-Inf),
    c(Inf,Inf,1),c(-0,0),c(0,-0),c(-3,-1,-1),c(NA_real_,3,NA_real_,2),
    numeric(),c(NaN,-Inf),c(1,NA_real_,2,NaN))
which.rows<-lapply(seq_along(which.cases),function(i) {
    x<-which.cases[[i]];best<-which.max(x)
    c(i,numbers(x),if(length(best))best-1L else -1L)
})
write.table(do.call(rbind,which.rows),file.path(out,"which-max.tsv"),sep="\t",quote=FALSE,
    row.names=FALSE,col.names=c("case_id","source_values","expected_first_maximum"))
jsonlite::write_json(list(status="ORIGINAL_R_MATRIX_OPERATOR_AND_WHICH_MAX_REFERENCE_ONLY",
    R=as.character(getRversion()),Matrix=as.character(packageVersion("Matrix")),
    weighted_cases=nrow(tab),score_cells=score.cells,which_max_cases=length(which.cases),
    original_Seurat_TransferData_function_executed=FALSE,anchors_fitted=FALSE,
    Azimuth_mapping_qualified=FALSE,source_equation="t(weights) %*% one_hot_reference_labels",
    source="Seurat6.0.1 R/integration.R TransferData",
    random_seed=20261202L,new_family_credit=0,whole_goal_complete=FALSE),
    file.path(out,"REFERENCE.json"),pretty=TRUE,auto_unbox=TRUE)
cat("COMPLETE_REFERENCE_SCORE_OPERATOR",nrow(tab),score.cells,length(which.cases),"\n")
