# Reconstruct a single-slide graph, then run the original igraph directly on it.
# The archive supplies neither a cell-to-patient map nor the original PCA or graph.
# Rscript --vanilla p051_graph.R COUNTS.rds IGRAPH_LIBRARY SCATER_LIBRARY NEW_DIR
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 4L, !file.exists(a[4L]))
.libPaths(c(a[2L], a[3L], .libPaths()))
pkgs <- c(igraph = "2.1.1", scater = "1.34.0", scran = "1.34.0", scuttle = "1.16.0")
for (pkg in names(pkgs)) stopifnot(as.character(packageVersion(pkg)) == pkgs[[pkg]])
suppressPackageStartupMessages(library(SingleCellExperiment))
dir.create(a[4L], mode = "0700")
z <- readRDS(a[1L])
x <- z$counts
area <- z$bins * 4  # Area of the contributing 2 µm square bins, in square micrometres.
totals <- Matrix::colSums(x)
detected <- Matrix::colSums(x > 0)
mito <- grepl("^MT-", rownames(x))
initial <- totals >= 10 & detected >= 10 & area >= 8 & z$label == "primary" &
           Matrix::colSums(x[mito,,drop=FALSE]) <= 0.15 * totals
density <- log2(totals[initial] / area[initial])
keep <- !scuttle::isOutlier(totals[initial], nmads=2.5, type="both", log=FALSE) &
        !scuttle::isOutlier(density, nmads=2.5, type="both", log=FALSE)
sce <- SingleCellExperiment(assays = list(counts = x[, which(initial)[keep], drop = FALSE]))
rm(z, x)
sce <- scuttle::logNormCounts(sce)
# A single slide is the analysis unit. The authors used patient blocks.
vars <- scran::modelGeneVar(sce)
genes <- scran::getTopHVGs(vars, fdr.threshold = 0.05)
stopifnot(length(genes) > 15L)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(2718L)
sce <- scater::runPCA(sce, subset_row = genes, ncomponents = 15)
stopifnot(ncol(reducedDim(sce, "PCA")) == 15L)
cat("Building original scran Jaccard SNN on", ncol(sce), "retained cells.\n")
g <- scran::buildSNNGraph(sce, type = "jaccard", use.dimred = "PCA")
stopifnot(!igraph::is_directed(g), igraph::vcount(g) == ncol(sce))
if (is.null(igraph::vertex_attr(g, "name"))) igraph::V(g)$name <- colnames(sce)
stopifnot(identical(as.character(igraph::V(g)$name), as.character(colnames(sce))),
          !any(grepl("[\t\r\n\\\\]", igraph::V(g)$name)), "weight" %in% igraph::edge_attr_names(g))
edge <- igraph::as_data_frame(g, what="edges")
edge$weight <- sprintf("%.17g", edge$weight)
emit <- function(x, name) utils::write.table(x, file.path(a[4L], name), sep="\t", quote=FALSE,
                                               row.names=FALSE, na="\\N", eol="\n")
emit(edge[,c("from","to","weight")], "edges.tsv")
emit(data.frame(name=igraph::V(g)$name), "vertices.tsv")
res <- c(0.5,1,2)  # Declared reconstruction controls, not published parameters.
set.seed(2718L)
mm <- ss <- list()
for (i in seq_along(res)) {
    fit <- igraph::cluster_louvain(g, resolution = res[i])
    m <- igraph::membership(fit)
    mm[[i]] <- data.frame(run=i,resolution=sprintf("%.17g",res[i]),vertex=igraph::V(g)$name,community=as.integer(m))
    ss[[i]] <- data.frame(run=i,resolution=sprintf("%.17g",res[i]),vertices=igraph::vcount(g),
        edges=igraph::ecount(g),communities=length(unique(m)),modularity=sprintf("%.17g",igraph::modularity(fit)))
}
emit(do.call(rbind,mm),"membership.tsv")
emit(do.call(rbind,ss),"summary.tsv")
emit(data.frame(deposited=length(totals),fixed_qc=sum(initial),retained=sum(keep),genes=nrow(sce),
                mitochondrial_features=sum(mito),hvgs=length(genes),pcs=15,edges=igraph::ecount(g)), "run.tsv")
writeLines(capture.output(sessionInfo()), file.path(a[4L],"R-session.txt"))
