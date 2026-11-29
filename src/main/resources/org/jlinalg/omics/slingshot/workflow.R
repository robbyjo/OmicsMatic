args<-commandArgs(TRUE);bundle<-args[1L];out<-file.path(bundle,"source");dir.create(out)
tryCatch({
    library(slingshot);library(jsonlite);library(digest)
    source(file.path(bundle,"original_guard.R"));source(file.path(bundle,"native_export.R"))
    r<-fromJSON(file.path(bundle,"effective-request.json"),simplifyVector=FALSE);lock<-fromJSON(file.path(bundle,"LOCK.json"),simplifyVector=FALSE)$editions[[r$edition]]
    archives<-lapply(lock$archives,function(x)file.path(bundle,x$name));before<-original_namespace_guard(archives,Sys.getenv("TMPDIR"));put_json(before,file.path(out,"original-namespace-before.json"))
    path<-file.path(bundle,"inputs","embedding-labels.rds");input.pin<-file_pin(path);input<-readRDS(path)
    stopifnot(is.list(input),identical(names(input),c("embedding","clusters")),is.matrix(input$embedding),is.numeric(input$embedding),all(is.finite(input$embedding)))
    x<-input$embedding;cl<-input$clusters;n<-nrow(x);p<-ncol(x);stopifnot(n>=2L,p>=2L)
    valid.names<-function(v) is.null(v)||(!anyNA(v)&&!anyDuplicated(v)&&all(nzchar(v)))
    stopifnot(valid.names(rownames(x)),valid.names(colnames(x)))
    if(is.matrix(cl)){
        stopifnot(is.numeric(cl),nrow(cl)==n,all(is.finite(cl)),all(cl>=0),valid.names(rownames(cl)),valid.names(colnames(cl)))
        if(!is.null(rownames(x))&&!is.null(rownames(cl)))stopifnot(identical(rownames(x),rownames(cl)))
        estimated.clusters<-ncol(cl)
    }else{
        stopifnot(is.atomic(cl)||is.factor(cl),length(cl)==n,!anyNA(cl),all(nzchar(as.character(cl))))
        if(is.numeric(cl))stopifnot(all(is.finite(cl)))
        if(!is.null(names(cl))&&!is.null(rownames(x)))stopifnot(identical(names(cl),rownames(x)))
        estimated.clusters<-length(unique(as.character(cl)))
    }
    stopifnot(n<=1000000L,p<=256L,estimated.clusters<=10000L,8*as.double(n)*(p+estimated.clusters)<=r$maximum_numeric_bytes)
    # Prefix diagnostics replay the same entire original model independently.
    # This declared budget is a capacity gate, never an input selection rule.
    diagnostic.products<-as.double(n)*estimated.clusters*p*(r$maximum_iterations+1)^2
    if(diagnostic.products>r$maximum_products)stop("Complete original convergence replay exceeds declared computation capacity; no input subset is selected")
    put_json(list(status="CAPTURED_WHOLE_TRUSTED_EMBEDDING_AND_LABELS",cells=n,dimensions=p,raw_cluster_class=class(cl),raw_embedding_rownames=if(is.null(rownames(x)))NULL else I(rownames(x)),raw_embedding_colnames=if(is.null(colnames(x)))NULL else I(colnames(x)),input=input.pin,complete_input_retained=TRUE,raw_missing_labels_repaired=FALSE,original_anonymous_dimension_names_allowed=TRUE,diagnostic_product_bound=diagnostic.products),file.path(out,"input-view.json"))
    set.seed(as.integer(r$random_seed));start<-unlist(r$start_clusters,use.names=FALSE);end<-unlist(r$end_clusters,use.names=FALSE)
    lin<-source_capture("lineages",getLineages(x,cl,start.clus=if(length(start))start else NULL,end.clus=if(length(end))end else NULL,dist.method=r$distance_method,use.median=FALSE,omega=r$omega,omega_scale=r$omega_scale),out)
    saveRDS(lin,file.path(out,"whole-original-lineages.rds"));effective.cl<-slingClusterLabels(lin)
    stopifnot(nrow(lin)==n,all(is.finite(effective.cl)),all(effective.cl>=0),ncol(effective.cl)>0L,all(c(start,end)%in%colnames(effective.cl)))
    export_lineage_geometry(lin,r$distance_method,file.path(out,"geometry"))
    initial.weights<-assay(lin,"weights");source_rank_normalizer(initial.weights,"rank-initial",out)
    primary<-source_capture("primary-curves",getCurves(lin,maxit=as.integer(r$maximum_iterations),thresh=r$convergence_threshold),out)
    saveRDS(primary,file.path(out,"whole-original-primary-curves.rds"));export_curve_state(primary,file.path(out,"primary"))
    prefixes<-list();rows<-list();converged<-FALSE
    for(k in 0:as.integer(r$maximum_iterations)){
        prefix<-source_capture(paste0("prefix-",k),getCurves(lin,maxit=k,thresh=r$convergence_threshold),out)
        saveRDS(prefix,file.path(out,paste0("whole-original-prefix-",k,".rds")));export_curve_state(prefix,file.path(out,paste0("prefix-",k)));prefixes[[k+1L]]<-prefix
        row<-list(maximum_iterations=k,stop_rule_met=FALSE)
        if(k>=1L){
            previous<-prefixes[[k]];old.weights<-if(k==1L)initial.weights else slingCurveWeights(prefixes[[k-1L]],as.probs=FALSE);new.weights<-slingCurveWeights(previous,as.probs=FALSE)
            source_rank_normalizer(old.weights,paste0("rank-iteration-",k),out)
            old.distances<-vapply(slingCurves(previous),function(z)z$dist_ind,numeric(n));new.distances<-vapply(slingCurves(prefix),function(z)z$dist_ind,numeric(n))
            old.objective<-sum(old.distances[old.weights>0]);new.objective<-sum(new.distances[new.weights>0]);stopifnot(is.finite(old.objective),is.finite(new.objective))
            row$old_objective<-old.objective;row$new_objective<-new.objective;row$stop_rule_met<-abs(old.objective-new.objective)<=r$convergence_threshold*old.objective
            # The original smoother receives the PREVIOUS internal curve weights,
            # not the newly reassigned W or post-loop returned prefix weights.
            for(l in seq_along(slingCurves(previous)))for(d in seq_len(p)){
                source_capture(paste0("spline-",k,"-",l,"-",d),stats::smooth.spline(slingCurves(previous)[[l]]$lambda,x[,d],w=old.weights[,l],df=5,tol=1e-4,keep.data=FALSE),out)
            }
        }
        rows[[k+1L]]<-row
        if(isTRUE(row$stop_rule_met)){
            stopifnot(identical(slingCurves(primary),slingCurves(prefix)),identical(slingPseudotime(primary),slingPseudotime(prefix)),identical(slingCurveWeights(primary),slingCurveWeights(prefix)))
            converged<-TRUE;break
        }
    }
    put_json(list(status=if(converged)"PASS_ORIGINAL_EXACT_CONVERGENCE_RULE"else"FAIL2_ORIGINAL_ITERATION_LIMIT_WITHOUT_CONVERGENCE",rows=rows,primary_iterations_requested=r$maximum_iterations,first_proven_converged_iteration=if(converged)k else NULL,threshold=r$convergence_threshold,original_default_smoother_fallback_needed=FALSE,independent_curve_refit=FALSE,prefixes_are_separate_unchanged_whole_original_calls=TRUE),file.path(out,"convergence.json"))
    if(!converged)stop("Original curve fit reached the explicitly requested iteration limit without satisfying its convergence rule. Original returned model and every whole prefix are retained; no complete result is admitted.")
    labels<-apply(effective.cl,1,function(v)if(sum(v)>0)which.max(v)else 0L)
    plot.original<-function(){plot(slingReducedDim(primary),col=labels+1L,asp=1,xlab=colnames(slingReducedDim(primary))[1L],ylab=colnames(slingReducedDim(primary))[2L]);lines(as.SlingshotDataSet(primary),type="l",lwd=2)}
    pdf(file.path(out,"original-slingshot-curves.pdf"),width=7,height=7);source_capture("plot-pdf",plot.original(),out);dev.off()
    png(file.path(out,"original-slingshot-curves.png"),width=840,height=840);source_capture("plot-png",plot.original(),out);dev.off()
    after<-original_namespace_guard(archives,Sys.getenv("TMPDIR"));put_json(after,file.path(out,"original-namespace-after.json"));stopifnot(identical(before,after),identical(file_pin(path),input.pin))
    put_json(loaded_file_identities(),file.path(out,"actual-mapped-files.json"))
    put_json(list(status="PASS_COMPLETE_ORIGINAL_SLINGSHOT_LINEAGES_CURVES",edition=r$edition,cells=n,dimensions=p,clusters=ncol(effective.cl),lineages=ncol(primary),proven_convergence_iteration=k,structural_missing_pseudotimes=sum(is.na(slingPseudotime(primary))),all_original_rank_normalizers_finite=TRUE,all_original_cells_retained=TRUE,source_namespace_unchanged=TRUE,source_patches=FALSE,original_primary_settings_unchanged=TRUE,tradeSeq_or_paper_reproduction_claimed=FALSE,whole_goal_complete=FALSE),file.path(out,"COMPLETED.json"))
},error=function(e){
    jsonlite::write_json(list(status="FAIL2_NO_COMPLETE_ORIGINAL_SLINGSHOT_RESULT",cause=conditionMessage(e),required_action="Keep the complete original input, runtime, actual producing JAR, warnings and every partial model/prefix. Diagnose before a NEW attempt. No source patches, input subsets, nonfinite/identifier repairs, silent parameter changes or old identity refreshes."),file.path(bundle,"SOURCE-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE)
    stop(e)
})
