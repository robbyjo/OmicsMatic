# Compare an independent upstream fit to every emitted cluster, component and gene score.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
ref <- readRDS(file.path(args[1],"direct.rds"))
results <- file.path(args[2],"results")
read <- function(name) read.delim(file.path(results,name),check.names=FALSE)
delta <- function(input,expected) {
    a <- as.matrix(input)
    b <- as.matrix(expected)
    stopifnot(identical(dim(a),dim(b)),all(is.finite(a)),all(is.finite(b)))
    d <- max(abs(a-b))
    stopifnot(d <= 1e-10)
    d
}
if (is.null(ref$subspots)) {
    out <- read("clusters.tsv")
    h <- read("harmony.tsv")
    stopifnot(identical(out$spot,ref$spot),identical(h$spot,ref$spot),all(out$row==ref$row),all(out$col==ref$col))
    for (q in names(ref$labels)) stopifnot(identical(as.integer(out[[q]]),as.integer(ref$labels[[q]])))
    evidence <- list(spots=nrow(out),cluster_counts=names(ref$labels),labels_compared=nrow(out)*length(ref$labels),
        harmony_components=ncol(h)-1L,maximum_harmony_difference=delta(h[,-1],ref$harmony))
} else {
    s <- read("spots.tsv"); sub <- read("subspots.tsv"); y <- read("expression.tsv"); pos <- read("positive.tsv")
    labels <- read("script29-positive.tsv")
    expected <- ref$script29[ref$script29$value>0,]
    stopifnot(identical(s$spot,ref$spots),identical(sub$subspot,ref$subspots),identical(sub$parent,ref$parent),
        all(s$cluster==ref$spot_clusters),all(sub$cluster==ref$sub_cluster),identical(y$subspot,ref$subspots),
        identical(names(y)[-1],rownames(ref$y)),identical(pos$marker,rownames(ref$y)),
        all(pos$positive_subspots==rowSums(ref$y>0)),all(pos$total_subspots==ncol(ref$y)),
        identical(labels$script_marker,expected$script_marker),max(abs(labels$value-expected$value))<1e-10)
    pc <- paste0("PC",1:7)
    evidence <- list(spots=nrow(s),subspots=nrow(sub),genes=nrow(ref$y),predictions_compared=length(ref$y),
        spot_pc_difference=delta(s[,pc],ref$pca), subspot_pc_difference=delta(sub[,pc],ref$enhanced_pca),
        coordinate_difference=delta(sub[,c("row","col","imagerow","imagecol")],ref$coords),
        expression_difference=delta(y[,-1],t(ref$y)),positive_values=nrow(expected),
        positive_values_with_script29_label_mismatch=sum(labels$script_marker!=labels$matrix_marker))
}
jsonlite::write_json(evidence,args[3],auto_unbox=TRUE,digits=16,pretty=TRUE)
