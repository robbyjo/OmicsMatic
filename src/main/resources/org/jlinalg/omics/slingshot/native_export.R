# Project capture helpers; no original namespace or scientific settings changed.
put_json<-function(value,path){
    if(file.exists(path))stop("NEW scientific output required: ",path)
    con<-file(path,"wb");on.exit(close(con));writeBin(charToRaw(paste0(jsonlite::toJSON(value,auto_unbox=TRUE,digits=17,pretty=TRUE,na="string",null="null"),"\n")),con)
}
file_pin<-function(path)list(bytes=unname(file.info(path)$size),sha256=digest::digest(path,file=TRUE,algo="sha256",serialize=FALSE))
loaded_file_identities<-function(){
    maps<-readLines("/proc/self/maps",warn=FALSE);paths<-sub("^.*?(/.*)$","\\1",maps[grepl("/",maps)]);paths<-sort(unique(normalizePath(paths[file.exists(paths)],mustWork=TRUE)))
    setNames(lapply(paths,file_pin),paths)
}
binary<-function(path,value,structural.na=FALSE){
    stopifnot(is.numeric(value),!any(is.nan(value)),!any(is.infinite(value)))
    if(!structural.na)stopifnot(!anyNA(value))
    shape<-dim(value);if(is.null(shape))shape<-length(value)
    wire<-if(length(shape)==2L)as.double(t(as.matrix(value)))else as.double(value)
    stopifnot(!file.exists(path));con<-file(path,"wb");writeBin(wire,con,size=8L,endian="little");close(con)
    list(shape=I(as.integer(shape)),storage=if(structural.na)"R_NA_OR_FINITE_FLOAT64_LE"else"IEEE754_FLOAT64_LE",identity=file_pin(path))
}
source_capture<-function(name,expr,out){
    notes<-list();messages<-list();bad<-FALSE;error<-NULL
    value<-tryCatch(withCallingHandlers(force(expr),warning=function(w){
        text<-conditionMessage(w);notes[[length(notes)+1L]]<<-list(category=class(w),message=text)
        if(grepl("converg|non.finite|NaN|infinite|singular|rank.deficient|not positive.definite",text,ignore.case=TRUE))bad<<-TRUE
        invokeRestart("muffleWarning")
    },message=function(m){messages[[length(messages)+1L]]<<-list(category=class(m),message=conditionMessage(m));invokeRestart("muffleMessage")}),error=function(e){error<<-conditionMessage(e);NULL})
    put_json(list(stage=name,warnings=notes,messages=messages,error=error,numerical_warning=bad),file.path(out,paste0(name,"-diagnostics.json")))
    if(!is.null(error))stop("Original source stage ",name," failed: ",error)
    if(bad){saveRDS(value,file.path(out,paste0(name,"-UNREPORTABLE.rds")));stop("Original numerical warning; returned object retained for ",name)}
    value
}
source_rank_normalizer<-function(weights,name,out){
    probability<-weights/rowSums(weights);normalizer<-sum(probability)
    finite<-all(is.finite(probability))&&is.finite(normalizer)&&normalizer>0
    put_json(list(stage=name,cells=nrow(weights),lineages=ncol(weights),zero_lineage_mass_rows_1based=I(which(rowSums(weights)==0)),nonfinite_probability_values=sum(!is.finite(probability)),global_normalizer=normalizer,finite_global_ranking=finite,original_expression="sum(W / rowSums(W))",original_weights_modified=FALSE),file.path(out,paste0(name,".json")))
    if(!finite){
        saveRDS(list(original_weights=weights,original_probability=probability,original_global_normalizer=normalizer),file.path(out,paste0(name,"-UNREPORTABLE.rds")))
        stop("Original Slingshot global weight-rank normalizer is nonfinite: zero total lineage-mass rows propagate NaN to all ranks. Whole input/lineages and raw probabilities are retained. No complete curve result is admitted. Verify authoritative cluster assignments or qualify an upstream method supporting this full population; do not remove cells, invent labels or repair NaN to obtain a pass.")
    }
    normalizer
}
export_curve_state<-function(x,folder){
    dir.create(folder);curves<-slingCurves(x);n<-nrow(x);p<-ncol(slingReducedDim(x));l<-length(curves)
    raw<-slingPseudotime(x,na=FALSE);masked<-slingPseudotime(x);w<-slingCurveWeights(x,as.probs=FALSE)
    stopifnot(identical(dim(raw),c(n,l)),identical(dim(w),c(n,l)),all(is.finite(raw)),all(is.finite(w)),all(w>=0&w<=1),identical(is.na(masked),w==0),identical(unname(masked[w>0]),unname(raw[w>0])))
    fields<-list(raw_pseudotimes=binary(file.path(folder,"raw-pseudotimes.f64"),raw),default_pseudotimes=binary(file.path(folder,"default-pseudotimes.f64"),masked,TRUE),weights=binary(file.path(folder,"weights.f64"),w))
    distances<-vapply(curves,function(z)z$dist_ind,numeric(n));stopifnot(all(is.finite(distances)),all(distances>=0))
    fields$distances<-binary(file.path(folder,"distances.f64"),distances)
    records<-list()
    for(j in seq_along(curves)){
        z<-curves[[j]];sub<-file.path(folder,paste0("curve-",j));dir.create(sub)
        records[[j]]<-list(projections=binary(file.path(sub,"projections.f64"),z$s),order=binary(file.path(sub,"order.f64"),as.double(z$ord)),lambda=binary(file.path(sub,"lambda.f64"),z$lambda),weights=binary(file.path(sub,"weights.f64"),z$w),distances=binary(file.path(sub,"distances.f64"),z$dist_ind),total_distance=unname(z$dist))
    }
    metadata<-list(cells=n,dimensions=p,lineages=l,fields=fields,curves=records,structural_missing_pseudotimes=sum(is.na(masked)),all_original_cells_retained=TRUE)
    put_json(metadata,file.path(folder,"metadata.json"));metadata
}
export_lineage_geometry<-function(lin,requested.method,folder){
    dir.create(folder);x<-slingReducedDim(lin);cl<-slingClusterLabels(lin);n<-nrow(x);p<-ncol(x);k<-ncol(cl)
    idx<-rowSums(cl)>0;xx<-x[idx,,drop=FALSE];cc<-cl[idx,,drop=FALSE]
    full<-requested.method=="scaled.full"||(requested.method=="slingshot"&&min(table(cc))>p)
    mode<-if(requested.method=="simple")"SIMPLE"else if(full)"SCALED_FULL"else"SCALED_DIAG"
    # Original createClusterMST uses rowmean's row-normalized weights. Original
    # getCurves initializes centers using raw column-weighted means instead.
    mst.centers<-if(k==1L)matrix(colMeans(x),1L,p,dimnames=list(colnames(cl),colnames(x)))else TrajectoryUtils::rowmean(xx,cc)
    curve.centers<-t(vapply(seq_len(k),function(j)MatrixGenerics::colWeightedMeans(x,w=cl[,j]),numeric(p)))
    rownames(curve.centers)<-colnames(cl);colnames(curve.centers)<-colnames(x)
    raw<-matrix(0,k,k);covariances<-list()
    if(k>1L){
        if(mode=="SIMPLE")raw<-as.matrix(dist(mst.centers))else{
            raw<-get(".dist_clusters_scaled",asNamespace("TrajectoryUtils"))(xx,cc,centers=mst.centers,full=full)
            normalized<-cc/rowSums(cc)
            for(j in seq_len(k)){weight<-normalized[,j];z<-t(t(xx)-mst.centers[j,])*sqrt(weight);covariances[[j]]<-crossprod(z)/(sum(weight)-1)}
        }
    }
    floor<-if(k==1L)0 else min(raw[raw>0])/1e6;stopifnot(is.finite(floor),k==1L||floor>0)
    distances<-pmax(raw,floor);diag(distances)<-0
    graph<-slingMST(lin);vertex.names<-igraph::vertex_attr(graph,"name");stopifnot(!anyDuplicated(vertex.names),setequal(vertex.names,colnames(cl)))
    graph.centers<-do.call(rbind,igraph::vertex_attr(graph,"coordinates"));graph.centers<-graph.centers[match(colnames(cl),vertex.names),,drop=FALSE]
    stopifnot(isTRUE(all.equal(unname(mst.centers),unname(graph.centers),tolerance=1e-12)))
    fields<-list(embedding=binary(file.path(folder,"embedding.f64"),x),memberships=binary(file.path(folder,"memberships.f64"),cl),mst_centers=binary(file.path(folder,"mst-centers.f64"),mst.centers),curve_centers=binary(file.path(folder,"curve-centers.f64"),curve.centers),raw_distances=binary(file.path(folder,"raw-distances.f64"),raw),distances=binary(file.path(folder,"distances.f64"),distances),initial_lineage_weights=binary(file.path(folder,"initial-lineage-weights.f64"),assay(lin,"weights")))
    cov.meta<-list();for(j in seq_along(covariances))cov.meta[[j]]<-binary(file.path(folder,paste0("covariance-",j,".f64")),covariances[[j]])
    edges<-igraph::as_data_frame(graph,what="edges")
    put_json(list(cells=I(rownames(x)),dimensions=I(colnames(x)),clusters=I(colnames(cl)),assigned_cell_indices_1based=I(which(idx)),lineages=lapply(slingLineages(lin),I),requested_distance_method=requested.method,effective_native_distance_mode=mode,source_table_element_frequencies=as.list(table(cc)),positive_distance_floor=floor,fields=fields,covariances=cov.meta,original_graph_edges=edges,graph_construction_independently_refit=FALSE),file.path(folder,"metadata.json"))
}
