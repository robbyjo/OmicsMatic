args <- commandArgs(TRUE)
bundle <- args[1L]
out <- file.path(bundle,"source")
stopifnot(dir.create(out))
library(scDblFinder)
library(jsonlite)
source(file.path(bundle,"original_guard.R"))
source(file.path(bundle,"native_export.R"))
warnings <- list()
tryCatch({
    request <- fromJSON(file.path(bundle,"effective-request.json"),simplifyVector=FALSE)
    lock <- fromJSON(file.path(bundle,"LOCK.json"),simplifyVector=FALSE)
    expected <- lock$editions[[request$edition]]
    stopifnot(as.character(getRversion())==expected$r_version,
              as.character(packageVersion("scDblFinder"))==request$edition)
    versions <- as.list(installed.packages()[,"Version"])
    versions <- versions[order(names(versions))]
    stopifnot(identical(versions,expected$packages))
    archive <- file.path(bundle,expected$archives$scDblFinder$name)
    guard <- original_namespace_guard(archive,out)
    stopifnot(guard$function_count==expected$original_definitions)
    input <- readRDS(file.path(bundle,"inputs/input-sce.rds"))
    stopifnot(is(input,"SingleCellExperiment"),"counts" %in% assayNames(input),
              nrow(input)>0L,ncol(input)>0L,ncol(input)<=request$maximum_model_rows)
    for(ids in list(rownames(input),colnames(input)))
        stopifnot(!is.null(ids),!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids))
    counts <- assay(input,"counts")
    stopifnot(is.matrix(counts) || is(counts,"dgCMatrix"))
    values <- if(is.matrix(counts))as.double(counts) else counts@x
    stopifnot(all(is.finite(values)),all(values>=0))
    for(column in list(request$clusters,request$samples)) {
        if(is.character(column)) {
            stopifnot(length(column)==1L,column %in% colnames(colData(input)))
            value <- input[[column]]
            stopifnot(length(value)==ncol(input),!anyNA(value),all(nzchar(as.character(value))))
        }
    }
    options <- request$scdblfinder_arguments
    if(length(options)==0L) options <- list()
    for(n in names(options)) if(is.list(options[[n]]))
        options[[n]] <- unlist(options[[n]],use.names=FALSE)
    invocation <- c(list(sce=input,clusters=request$clusters,samples=request$samples,
                          returnType="table"),options)
    defaults <- paste(deparse(formals(scDblFinder),width.cutoff=500L),collapse="\n")
    write_json(list(requested_arguments=request$scdblfinder_arguments,
        clusters=request$clusters,samples=request$samples,
        controlled_return_type="table",original_default_expressions=defaults,
        no_external_cell_or_feature_selection=TRUE),
        file.path(out,"effective-arguments.json"),auto_unbox=TRUE,pretty=TRUE,null="null")
    set.seed(as.integer(request$random_seed))
    result <- withCallingHandlers(do.call(scDblFinder,invocation),
        warning=function(w){warnings[[length(warnings)+1L]] <<- conditionMessage(w)})
    saveRDS(result,file.path(out,"raw-original-result.rds"))
    saveRDS(metadata(result),file.path(out,"raw-original-metadata.rds"))
    write.table(as.data.frame(result),file.path(out,"raw-original-result.tsv"),
                sep="\t",row.names=TRUE,col.names=NA,quote=TRUE,na="NA")
    write_json(list(warnings=warnings),file.path(out,"diagnostics.json"),auto_unbox=TRUE,pretty=TRUE)
    if(any(grepl("did not converge|iteration limit|non-finite|nonfinite|NaNs produced|infinite",
                 unlist(warnings),ignore.case=TRUE)))
        stop("Original numerical/convergence warning prevents complete admission; preserve original result and diagnostics")
    scope <- export_native(result,input,request,file.path(out,"native-output"))
    after <- file.path(out,"namespace-after")
    stopifnot(dir.create(after))
    after.guard <- original_namespace_guard(archive,after)
    stopifnot(after.guard$function_count==expected$original_definitions)
    maps <- readLines("/proc/self/maps",warn=FALSE)
    loaded <- sub("^.*?(/.*)$","\\1",maps[grepl("/",maps)])
    loaded <- sort(unique(loaded[file.exists(loaded)]))
    # The contained bound OpenSSL executable hashes files without an extra R package.
    write_json(setNames(lapply(loaded,source_file_identity),loaded),
        file.path(out,"actual-mapped-files.json"),auto_unbox=TRUE,pretty=TRUE)
    write_json(list(status="PASS_COMPLETE_ORIGINAL_SCDBLFINDER_DOUBLETS",
        edition=request$edition,original_namespace_functions=guard$function_count,
        source_namespace_unchanged=TRUE,all_original_input_cells_retained=TRUE,
        complete_original_result_retained=TRUE,all_scores_finite=TRUE,
        observed_cells=scope$observed_cells,all_result_rows=scope$rows,
        classifier_independently_reconstructed=FALSE,whole_goal_complete=FALSE),
        file.path(out,"COMPLETED.json"),auto_unbox=TRUE,pretty=TRUE)
},error=function(e){
    failure <- list(status="FAIL2_NO_COMPLETE_ORIGINAL_SCDBLFINDER_RESULT",
        cause=conditionMessage(e),warnings=warnings,
        required_action=paste("Preserve complete input, raw/partial result, runtime and actual producing JAR.",
            "Read diagnostics and process stderr; diagnose before a NEW output.",
            "No upstream patches, external input subsets, identifier/nonfinite repairs,",
            "silent settings changes or saved-identity refreshes."))
    write_json(failure,file.path(bundle,"SOURCE-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE)
    quit(status=2L)
})
