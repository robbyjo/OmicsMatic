# SPDX-License-Identifier: GPL-3.0-or-later
# Original imcRtools spatial methods with normalized tabular inputs and outputs.
args <- commandArgs(trailingOnly = TRUE)
op <- args[1]
options(digits = 17)
read_table <- function(path) {
    x <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE,
                    colClasses = "character", na.strings = character(), quote = "", comment.char = "")
    if (anyDuplicated(names(x))) stop("Duplicate column names in ", path)
    x
}
required <- c("imcRtools", "SpatialExperiment", "SingleCellExperiment", "S4Vectors", "BiocParallel")
absent <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) {
    message("SKIP3. Install the Bioconductor packages: ", paste(absent, collapse = ", "),
            ". Use BiocManager::install() in the R library used by --rscript.")
    quit(status = 3)
}
write_tsv <- function(x,path) {
    write.table(x,path,sep = "\t",quote = FALSE,row.names = FALSE,na = "NA")
}
cells <- read_table(args[2])
type_column <- args[4]
group_column <- args[5]
cols <- c("cell_id","image","x","y")
if (op != "graph") cols <- c(cols,type_column)
if (op == "interactions") cols <- c(cols,group_column)
if (!all(cols %in% names(cells))) stop("Missing cell columns: ", paste(setdiff(cols,names(cells)), collapse=", "))
if (!nrow(cells) || anyDuplicated(cells$cell_id) ||
    any(vapply(cells[cols],function(x) any(x %in% c("", "NA")), logical(1))))
    stop("Input cells have duplicated IDs or missing identifiers, coordinates or phenotypes")
xy <- cbind(Pos_X = as.numeric(cells$x), Pos_Y = as.numeric(cells$y))
if (any(!is.finite(xy))) stop("Nonfinite spatial coordinates")
dummy <- matrix(0L,nrow=1,ncol=nrow(cells),dimnames=list("unused",cells$cell_id))
cd <- S4Vectors::DataFrame(cells, row.names = cells$cell_id, check.names = FALSE)
spe <- SpatialExperiment::SpatialExperiment(assays=list(counts=dummy),colData=cd,spatialCoords=xy)
versions <- data.frame(package=c("R",required),version=c(as.character(getRversion()),
                       vapply(required,function(p) as.character(packageVersion(p)),character(1))))
write_tsv(versions,"versions.tsv")
pair <- "spatial_graph"
if (op == "graph") {
    built <- imcRtools::buildSpatialGraph(spe,img_id="image",type="delaunay",
        max_dist=as.numeric(args[6]),coords=c("Pos_X","Pos_Y"),name=pair)
    links <- as.data.frame(SingleCellExperiment::colPair(built,pair))
    write_tsv(data.frame(from=colnames(built)[links$from],to=colnames(built)[links$to]),"edges.tsv")
} else {
    links <- read_table(args[3])
    if (!all(c("from","to") %in% names(links))) stop("Edges require from and to column headers")
    a <- match(links$from,cells$cell_id)
    b <- match(links$to,cells$cell_id)
    if (anyNA(a) || anyNA(b)) stop("Edge endpoint absent from cell table")
    if (any(cells$image[a] != cells$image[b])) stop("An edge crosses image boundaries")
    SingleCellExperiment::colPair(spe,pair) <- S4Vectors::SelfHits(a,b,nnode=nrow(cells))
    if (op == "interactions") {
        result <- imcRtools::testInteractions(spe,group_by=group_column,label=type_column,
            colPairName=pair,method="classic",iter=as.integer(args[7]),p_threshold=as.numeric(args[9]),
            BPPARAM=BiocParallel::SerialParam(RNGseed=as.integer(args[8])))
        write_tsv(as.data.frame(result),"interactions.tsv")
    } else if (op == "neighborhoods") {
        aggregated <- imcRtools::aggregateNeighbors(spe,colPairName=pair,
            aggregate_by="metadata",count_by=type_column,proportions=TRUE)
        z <- as.matrix(aggregated$aggregatedNeighbors)
        set.seed(as.integer(args[8]))
        fit <- stats::kmeans(z,centers=as.integer(args[10]),nstart=100L,iter.max=1000L)
        write_tsv(data.frame(cell_id=colnames(spe),image=cells$image,cluster=unname(fit$cluster)),"clusters.tsv")
        write_tsv(data.frame(cluster=seq_len(nrow(fit$centers)),fit$centers,check.names=FALSE),"centers.tsv")
    } else stop("Unknown imcRtools operation")
}
