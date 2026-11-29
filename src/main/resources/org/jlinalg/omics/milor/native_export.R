put_json <- function(value,path) {
    if(file.exists(path))stop("NEW scientific metadata path required: ",path)
    raw <- charToRaw(paste0(jsonlite::toJSON(value,auto_unbox=TRUE,digits=17,pretty=TRUE,na="string",null="null"),"\n"))
    con<-file(path,"wb");on.exit(close(con));writeBin(raw,con)
}
file_pin <- function(path)list(bytes=unname(file.info(path)$size),sha256=digest::digest(path,algo="sha256",file=TRUE,serialize=FALSE))
binary <- function(path,value) {
    stopifnot(is.numeric(value),all(is.finite(value)))
    shape<-dim(value);if(is.null(shape))shape<-length(value)
    wire<-if(length(shape)==2L)as.double(t(as.matrix(value)))else as.double(value)
    con<-file(path,"wb");writeBin(wire,con,size=8L,endian="little");close(con)
    list(shape=I(as.integer(shape)),storage="IEEE754_FLOAT64_LE",identity=file_pin(path))
}
source_capture <- function(stage,expr,folder) {
    notes<-list();bad<-FALSE;error<-NULL
    value<-tryCatch(withCallingHandlers(force(expr),warning=function(w){
        message<-conditionMessage(w);notes[[length(notes)+1L]]<<-list(category=class(w),message=message)
        if(grepl("converg|non.finite|NaN|infinite|rank.deficient|Partial NA|zero sample variances|non.estimable|zero librar|not positive.definite",message,ignore.case=TRUE))bad<<-TRUE
        invokeRestart("muffleWarning")
    }),error=function(e){error<<-conditionMessage(e);NULL})
    put_json(list(stage=stage,warnings=notes,error=error,numerical_warning=bad),file.path(folder,paste0(stage,"-diagnostics.json")))
    if(!is.null(error))stop("Original source stage ",stage," failed: ",error)
    if(bad){saveRDS(value,file.path(folder,paste0(stage,"-UNREPORTABLE.rds")));stop("Original source numerical warning; returned source value preserved for ",stage)}
    value
}
source_connectivity <- function(x,mode,d,embedding.name) {
    if(mode=="graph-overlap"){
        overlap<-Matrix::crossprod(nhoods(x));diag(overlap)<-0;return(as.double(Matrix::rowSums(overlap)))
    }
    if(mode=="neighbour-distance")return(vapply(seq_len(ncol(nhoods(x))),function(j){
        e<-as.matrix(dist(reducedDim(x,embedding.name)[nhoods(x)[,j]>0,,drop=FALSE]));mean(e[lower.tri(e,diag=FALSE)])
    },numeric(1)))
    if(mode=="max")return(vapply(nhoodDistances(x),max,numeric(1)))
    stopifnot(mode=="k-distance")
    vapply(seq_along(nhoodIndex(x)),function(j){
        i<-nhoodIndex(x)[[j]];local<-nhoodDistances(x)[[as.character(i)]]
        row<-if(is.null(rownames(local)))which(which(nhoods(x)[,j]!=0)==i)else rownames(reducedDim(x,embedding.name))[i]
        v<-as.numeric(local[row,]);sort(v[v>0])[x@.k]
    },numeric(1))
}
export_complete_native_view <- function(x,da,expression,annotations,folder,d,annotation.column,sample.column,embedding.name) {
    native<-file.path(folder,"native");dir.create(native)
    source.cells<-colnames(x);source.genes<-rownames(x);cells<-coordinate_keys(source.cells,ncol(x));genes<-coordinate_keys(source.genes,nrow(x));hoods<-colnames(nhoods(x));stopifnot(!anyDuplicated(cells),!anyDuplicated(hoods),all(nhoods(x)@x==1))
    members<-lapply(seq_len(ncol(nhoods(x))),function(j)I(as.integer(which(nhoods(x)[,j]!=0))-1L))
    graph.edges<-igraph::as_edgelist(graph(x),names=FALSE)
    adjacency<-lapply(seq_len(ncol(x)),function(i)I(as.integer(igraph::neighbors(graph(x),i))-1L))
    sample<-colData(x)[[sample.column]];types<-colData(x)[[annotation.column]]
    md<-list(graph_k=x@.k,cells=I(cells),genes=I(genes),source_cell_identifiers=nullable_array(source.cells),source_gene_identifiers=nullable_array(source.genes),cell_keys_are_positional_coordinates=is.null(source.cells),gene_keys_are_positional_coordinates=is.null(source.genes),neighborhoods=I(hoods),members=members,
        centers_zero_based=I(as.integer(unlist(nhoodIndex(x)))-1L),adjacency=adjacency,
        graph_undirected=!igraph::is_directed(graph(x)),graph_edges=nrow(graph.edges),
        sample_values=I(as.character(sample)),sample_factor_levels=I(if(is.factor(sample))levels(sample)else unique(as.character(sample))),
        sample_was_factor=is.factor(sample),count_rows=I(rownames(nhoodCounts(x))),count_columns=I(colnames(nhoodCounts(x))),
        cell_type_values=I(as.character(types)),cell_type_factor_levels=I(if(is.factor(types))levels(types)else unique(as.character(types))),
        cell_type_was_factor=is.factor(types),annotation_labels=I(as.character(annotations[[annotation.column]])),annotation_fractions=binary(file.path(native,"annotation-fractions.f64"),annotations[[paste0(annotation.column,"_fraction")]]),
        counts=binary(file.path(native,"counts.f64"),as.matrix(nhoodCounts(x))),
        expression=binary(file.path(native,"expression.f64"),as.matrix(logcounts(x))),
        neighborhood_expression=binary(file.path(native,"neighborhood-expression.f64"),as.matrix(nhoodExpression(expression))),
        embedding=binary(file.path(native,"embedding.f64"),reducedDim(x,embedding.name)[,seq_len(d),drop=FALSE]),
        embedding_for_neighbour_distance=binary(file.path(native,"embedding-all-dimensions.f64"),reducedDim(x,embedding.name)),
        pvalues=binary(file.path(native,"pvalues.f64"),da[order(da$Nhood),]$PValue),spatial_weights=list())
    for(mode in c("k-distance","neighbour-distance","max","graph-overlap")){
        connectivity<-source_connectivity(x,mode,d,embedding.name)
        fdr<-source_capture(paste0("fdr-",mode),graphSpatialFDR(x.nhoods=nhoods(x),graph=graph(x),weighting=mode,k=x@.k,
            pvalues=da[order(da$Nhood),]$PValue,indices=nhoodIndex(x),distances=nhoodDistances(x),reduced.dimensions=reducedDim(x,embedding.name)),folder)
        md$spatial_weights[[mode]]<-list(connectivity=binary(file.path(native,paste0(mode,"-connectivity.f64")),connectivity),adjusted=binary(file.path(native,paste0(mode,"-fdr.f64")),fdr))
    }
    put_json(md,file.path(native,"metadata.json"));invisible(md)
}

nullable_array <- function(x)if(is.null(x))NULL else I(x)
coordinate_keys <- function(x,n)if(is.null(x))as.character(seq_len(n))else x
