# Independent direct original calls on the complete original mockSCE fixture.
args <- commandArgs(TRUE)
library(scran)
library(jsonlite)
if(args[[1L]]=="--make-fixture") {
    out <- args[[2L]];stopifnot(length(args)==3L,as.character(packageVersion("scran"))==args[[3L]],dir.create(out))
    set.seed(28634L)
    sce <- scuttle::mockSCE()
    sce <- scuttle::logNormCounts(sce)
    sce$patient <- factor(rep(paste0("patient",1:4),length.out=ncol(sce)))
    sce$group <- factor(rep(c("typeA","typeB","typeC"),length.out=ncol(sce)))
    sce$covariate <- seq_len(ncol(sce))/ncol(sce)
    sce$confounded <- as.numeric(sce$group=="typeA")
    reducedDim(sce,"PCA") <- prcomp(t(logcounts(sce)),rank.=50L)$x
    saveRDS(sce,file.path(out,"whole-sce.rds"))
    bad <- sce;colnames(bad)[2L] <- colnames(bad)[1L];saveRDS(bad,file.path(out,"duplicate-cell.rds"))
    bad <- sce;logcounts(bad)[1L,1L] <- NaN;saveRDS(bad,file.path(out,"nonfinite-assay.rds"))
    saveRDS(list(not="SingleCellExperiment"),file.path(out,"not-sce.rds"))
    # A complete separate sparse computational fixture. Its dense equivalent
    # exceeds the default numeric cap while its actual stored payload fits.
    set.seed(78521L)
    large.expression <- Matrix::rsparsematrix(2000L,100000L,density=.05,
        rand.x=function(n)rpois(n,2)+1)
    dimnames(large.expression) <- list(paste0("gene.",seq_len(nrow(large.expression))),
        paste0("cell.",seq_len(ncol(large.expression))))
    large <- SingleCellExperiment(list(logcounts=large.expression))
    saveRDS(large,file.path(out,"whole-large-sparse-sce.rds"))
    write_json(list(status="COMPLETE_SEPARATE_SPARSE_COMPUTATIONAL_FIXTURE",features=nrow(large),cells=ncol(large),
        stored_numeric_bytes=as.double(length(large.expression@x))*8,
        dense_equivalent_numeric_bytes=as.double(nrow(large))*ncol(large)*8,
        extra_input_subsets=FALSE,author_dataset=FALSE),file.path(out,"LARGE-SPARSE-FIXTURE.json"),auto_unbox=TRUE,pretty=TRUE)
    write_json(list(status="COMPLETE_ORIGINAL_MOCKSCE_FIXTURE",features=nrow(sce),cells=ncol(sce),
        normalization="separate unchanged scuttle::logNormCounts",PCA="separate stats::prcomp over all features/cells; rank50",external_cell_or_gene_subset=FALSE,
        author_dataset=FALSE),file.path(out,"FIXTURE.json"),auto_unbox=TRUE,pretty=TRUE)
} else {
    stopifnot(args[[1L]]=="--compare",length(args)==4L)
    request <- fromJSON(args[[2L]],simplifyVector=FALSE)
    stopifnot(as.character(packageVersion("scran"))==request$edition)
    input <- readRDS(request$input_sce_rds)
    actual <- readRDS(file.path(args[[3L]],"source/raw-original-result.rds"))
    block <- if(is.null(request$block_column))NULL else input[[request$block_column]]
    design <- if(length(request$design_columns))do.call(cbind,lapply(request$design_columns,function(n)input[[n]])) else NULL
    if(!is.null(design))colnames(design) <- unlist(request$design_columns,use.names=FALSE)
    set.seed(as.integer(request$random_seed))
    if(request$operation=="VARIANCE_HVG") {
        wanted <- do.call(scran::modelGeneVar,c(list(x=input,assay.type=request$assay,
            block=block,design=design),request$model_arguments))
        wanted.hvg <- do.call(scran::getTopHVGs,c(list(stats=wanted,row.names=FALSE),request$hvg_arguments))
        actual.hvg <- readRDS(file.path(args[[3L]],"source/raw-original-hvg-indices.rds"))
        stopifnot(identical(wanted.hvg,actual.hvg))
    } else if(request$operation=="SNN_GRAPH") {
        wanted <- do.call(scran::buildSNNGraph,c(list(x=input,use.dimred=request$reduced_dimension),request$graph_arguments))
    } else {
        call <- c(list(x=input,groups=input[[request$groups_column]],assay.type=request$assay,
            block=block,log.p=FALSE),request$marker_arguments)
        if(!is.null(design))call$design <- design
        wanted <- do.call(scran::findMarkers,call)
    }
    saveRDS(wanted,file.path(dirname(args[[4L]]),"fresh-original-result.rds"))
    checked <- 0;curve.points <- 0
    exact <- function(a,b) {
        if(!identical(a,b,num.eq=FALSE,single.NA=FALSE))stop("Complete original typed field differs")
        checked <<- checked+length(a)
    }
    compare.metadata <- function(a,b,points) {
        exact(names(a),names(b))
        for(name in names(a)) {
            x <- a[[name]];y <- b[[name]]
            if(is.function(x)) {
                stopifnot(is.function(y),identical(formals(x),formals(y)),identical(body(x),body(y)))
                exact(x(points),y(points));curve.points <<- curve.points+length(points)
            } else if(is.list(x))compare.metadata(x,y,points) else exact(x,y)
        }
    }
    compare.table <- function(a,b) {
        stopifnot(is(a,"DataFrame"),is(b,"DataFrame"))
        exact(dim(a),dim(b));exact(rownames(a),rownames(b));exact(colnames(a),colnames(b))
        for(name in colnames(a)) {
            if(is(a[[name]],"DataFrame"))compare.table(a[[name]],b[[name]]) else exact(a[[name]],b[[name]])
        }
        points <- if("mean" %in% colnames(a))a$mean else numeric()
        compare.metadata(metadata(a),metadata(b),points)
    }
    if(request$operation=="SNN_GRAPH") {
        exact(igraph::vcount(actual),igraph::vcount(wanted));exact(igraph::ecount(actual),igraph::ecount(wanted))
        exact(igraph::is_directed(actual),igraph::is_directed(wanted))
        exact(igraph::as_edgelist(actual,names=FALSE),igraph::as_edgelist(wanted,names=FALSE))
        exact(igraph::E(actual)$weight,igraph::E(wanted)$weight)
        exact(igraph::vertex_attr(actual),igraph::vertex_attr(wanted));exact(igraph::graph_attr(actual),igraph::graph_attr(wanted))
    } else if(request$operation=="VARIANCE_HVG")compare.table(actual,wanted)
    else {
        exact(names(actual),names(wanted))
        for(name in names(actual))compare.table(actual[[name]],wanted[[name]])
    }
    write_json(list(status="PASS_WHOLE_ORIGINAL_SCRAN_RESULT_COMPARISON",operation=request$operation,edition=as.character(packageVersion("scran")),
        features=nrow(input),cells=ncol(input),complete_typed_values_checked=checked,
        original_metadata_curve_points_checked=curve.points,all_result_rows_compared=TRUE,
        extra_input_subsets=FALSE,author_recipe_reproduced=FALSE,whole_goal_complete=FALSE),
        args[[4L]],auto_unbox=TRUE,pretty=TRUE)
}
