args <- commandArgs(TRUE)
bundle <- args[[1L]];out <- file.path(bundle,"source")
stopifnot(dir.create(out))
library(scran)
library(jsonlite)
source(file.path(bundle,"original_guard.R"))
source(file.path(bundle,"native_export.R"))
warnings <- list()
tryCatch({
    request <- fromJSON(file.path(bundle,"effective-request.json"),simplifyVector=FALSE)
    lock <- fromJSON(file.path(bundle,"LOCK.json"),simplifyVector=FALSE)
    expected <- lock$editions[[request$edition]]
    stopifnot(as.character(getRversion())==expected$r_version,
              as.character(packageVersion("scran"))==request$edition)
    versions <- as.list(installed.packages()[,"Version"])
    versions <- versions[order(names(versions))]
    stopifnot(identical(versions,expected$packages))
    archive <- file.path(bundle,expected$archives$scran$name)
    guard <- original_namespace_guard(archive,out,request$edition)
    stopifnot(guard$function_count==expected$original_definitions)
    input <- readRDS(file.path(bundle,"inputs/input-sce.rds"))
    stopifnot(is(input,"SingleCellExperiment"),nrow(input)>0L,ncol(input)>0L,
              nrow(input)<=request$maximum_features,ncol(input)<=request$maximum_cells)
    for(ids in list(rownames(input),colnames(input)))
        stopifnot(!is.null(ids),!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids))
    column <- function(name) {
        if(is.null(name)) return(NULL)
        stopifnot(name %in% colnames(colData(input)))
        value <- input[[name]]
        stopifnot(length(value)==ncol(input),!anyNA(value),all(nzchar(as.character(value))))
        value
    }
    block <- column(request$block_column);groups <- column(request$groups_column)
    design <- NULL
    if(length(request$design_columns)) {
        columns <- lapply(request$design_columns,column)
        stopifnot(all(vapply(columns,is.numeric,logical(1))))
        design <- do.call(cbind,columns)
        colnames(design) <- unlist(request$design_columns,use.names=FALSE)
        stopifnot(all(is.finite(design)))
    }
    stopifnot(is.null(block)||is.null(design))
    if(request$operation=="SNN_GRAPH") {
        stopifnot(request$reduced_dimension %in% reducedDimNames(input))
        coordinates <- reducedDim(input,request$reduced_dimension)
        stopifnot(is.matrix(coordinates),nrow(coordinates)==ncol(input),ncol(coordinates)>0L,
                  length(coordinates)*8<=request$maximum_numeric_bytes,all(is.finite(coordinates)))
        function.name <- "buildSNNGraph"
        scientific <- request$graph_arguments
        invocation <- c(list(x=input,use.dimred=request$reduced_dimension),scientific)
    } else {
        stopifnot(request$assay %in% assayNames(input))
        expression <- assay(input,request$assay)
        stopifnot(is.matrix(expression)||is(expression,"dgCMatrix"))
        stored.values <- if(is.matrix(expression))as.double(length(expression)) else as.double(length(expression@x))
        stopifnot(stored.values*8<=request$maximum_numeric_bytes)
        values <- if(is.matrix(expression))as.double(expression) else expression@x
        stopifnot(all(is.finite(values)))
        if(request$operation=="VARIANCE_HVG") {
            function.name <- "modelGeneVar";scientific <- request$model_arguments
            invocation <- c(list(x=input,assay.type=request$assay,block=block,design=design),scientific)
        } else {
            stopifnot(!is.null(groups),length(unique(groups))>=2L)
            function.name <- "findMarkers";scientific <- request$marker_arguments
            invocation <- c(list(x=input,assay.type=request$assay,groups=groups,block=block,
                                design=design,log.p=FALSE),scientific)
            # Only the original t-test branch accepts the optional numeric
            # design; other source tests receive no invented design argument.
            if(is.null(design))invocation$design <- NULL
        }
    }
    write_json(list(operation=request$operation,function_name=function.name,
        arguments=scientific,assay=request$assay,block_column=request$block_column,
        groups_column=request$groups_column,design_columns=request$design_columns,
        reduced_dimension=request$reduced_dimension,hvg_arguments=request$hvg_arguments,
        original_default_expressions=paste(deparse(formals(get(function.name,asNamespace("scran"))),
            width.cutoff=500L),collapse="\n"),no_external_cell_or_feature_subset=TRUE,
        author_model_matrix_inferred=FALSE),file.path(out,"effective-arguments.json"),
        auto_unbox=TRUE,pretty=TRUE,null="null")
    set.seed(as.integer(request$random_seed))
    result <- withCallingHandlers(do.call(get(function.name,asNamespace("scran")),invocation),
        warning=function(w){warnings[[length(warnings)+1L]] <<- conditionMessage(w)})
    saveRDS(result,file.path(out,"raw-original-result.rds"))
    if(request$operation=="VARIANCE_HVG")saveRDS(metadata(result),file.path(out,"raw-original-metadata.rds"))
    write_json(list(warnings=warnings),file.path(out,"diagnostics.json"),auto_unbox=TRUE,pretty=TRUE)
    if(any(grepl("did not converge|iteration limit|non-finite|nonfinite|NaNs produced|infinite",
                 unlist(warnings),ignore.case=TRUE)))
        stop("Original numerical/convergence warning; raw results retained, no complete result admitted")
    hvgs <- NULL
    if(request$operation=="VARIANCE_HVG") {
        hvgs <- do.call(getTopHVGs,c(list(stats=result,row.names=FALSE),request$hvg_arguments))
        saveRDS(hvgs,file.path(out,"raw-original-hvg-indices.rds"))
    }
    scope <- export_native(result,input,request,file.path(out,"native-output"),hvgs)
    after <- file.path(out,"namespace-after");stopifnot(dir.create(after))
    after.guard <- original_namespace_guard(archive,after,request$edition)
    stopifnot(after.guard$function_count==expected$original_definitions)
    maps <- readLines("/proc/self/maps",warn=FALSE)
    loaded <- sub("^.*?(/.*)$","\\1",maps[grepl("/",maps)])
    loaded <- sort(unique(loaded[file.exists(loaded)]))
    write_json(setNames(lapply(loaded,source_file_identity),loaded),
        file.path(out,"actual-mapped-files.json"),auto_unbox=TRUE,pretty=TRUE)
    write_json(list(status="PASS_COMPLETE_ORIGINAL_SCRAN_OPERATION",edition=request$edition,
        operation=request$operation,features=nrow(input),cells=ncol(input),
        original_namespace_functions=guard$function_count,source_namespace_unchanged=TRUE,
        all_original_input_cells_and_features_retained=TRUE,complete_original_result_retained=TRUE,
        author_recipe_reproduced=FALSE,whole_goal_complete=FALSE),file.path(out,"COMPLETED.json"),
        auto_unbox=TRUE,pretty=TRUE)
},error=function(error) {
    failure <- list(status="FAIL2_NO_COMPLETE_ORIGINAL_SCRAN_RESULT",cause=conditionMessage(error),
        warnings=warnings,required_action=paste("Read raw diagnostics. Preserve complete input and raw/partial result.",
        "Diagnose before a NEW output. No source patches, identifier/nonfinite repairs, input subsets,",
        "silent option/version changes, automatic design inference or saved-binding refreshes."))
    write_json(failure,file.path(bundle,"SOURCE-FAILURE.json"),auto_unbox=TRUE,pretty=TRUE)
    quit(status=2L)
})
