# Export the whole original result and transparent downstream diagnostics.
# The complete original result RDS is saved before this function is called.
source_file_identity <- function(path) {
    prefix <- dirname(dirname(normalizePath(R.home(),mustWork=TRUE)))
    executable <- file.path(prefix,"bin/openssl")
    stopifnot(file.exists(executable))
    value <- system2(executable,c("dgst","-sha256",shQuote(path)),stdout=TRUE)
    stopifnot(length(value)==1L,is.null(attr(value,"status")))
    sha <- sub("^.*= ","",value)
    stopifnot(grepl("^[a-f0-9]{64}$",sha))
    list(bytes=file.info(path)$size,sha256=sha)
}
export_native <- function(result,input,request,out) {
    stopifnot(is(result,"DFrame") || is.data.frame(result))
    n <- nrow(result)
    observed <- result$src=="real"
    stopifnot(length(observed)==n,!anyNA(observed),
              all(result$src %in% c("real","artificial")),
              identical(as.character(result$type),ifelse(observed,"real","doublet")))
    original.ids <- colnames(input)
    ids <- rownames(result)
    stopifnot(!anyNA(ids),all(nzchar(ids)),!anyDuplicated(ids[observed]))
    map <- match(original.ids,ids)
    stopifnot(!anyNA(map),sum(observed)==length(original.ids),
              all(observed[map]),setequal(which(observed),map))
    stopifnot(dir.create(out))
    if(n>request$maximum_model_rows) stop("Complete original result exceeds declared model-row capacity; no prefix admitted")
    score <- as.double(result$score)
    labels <- as.character(result$class)
    if(length(score)!=n || any(!is.finite(score)) ||
       any(score<0 | score>1) || length(labels)!=n ||
       anyNA(labels) || any(!labels %in% c("singlet","doublet")))
        stop("Nonfinite, unavailable or invalid original score/class; retain the raw original result")
    group <- if(is.null(result$sample))rep("all",n)else as.character(result$sample)
    stopifnot(length(group)==n,!anyNA(group),all(nzchar(group)))
    order <- if(is.null(result$sample))"all" else levels(droplevels(as.factor(result$sample)))
    thresholds <- metadata(result)$scDblFinder.threshold
    stopifnot(is.numeric(thresholds),all(is.finite(thresholds)))
    # A scalar threshold is valid only for a single source model group.
    if(length(order)==1L && length(thresholds)==1L) {
        mapped <- rep(as.double(thresholds),n)
        group.thresholds <- setNames(as.double(thresholds),order)
    } else {
        stopifnot(!is.null(names(thresholds)),!anyDuplicated(names(thresholds)),
                  setequal(names(thresholds),order))
        mapped <- as.double(thresholds[group])
        group.thresholds <- thresholds[order]
    }
    fields <- list()
    write.field <- function(name,value) {
        path <- file.path(out,paste0(name,".f64"))
        con <- file(path,"wb");writeBin(as.double(value),con,size=8,endian="little");close(con)
        fields[[name]] <<- list(file=basename(path),identity=source_file_identity(path))
    }
    write.field("score",score)
    write.field("class_doublet",labels=="doublet")
    write.field("is_real",observed)
    write.field("threshold",mapped)
    write.field("original_row",map)
    if(sum(vapply(fields,function(x)x$identity$bytes,numeric(1)))>request$maximum_numeric_bytes)
        stop("Complete original numeric export exceeds declared capacity; no row subset admitted")
    groups <- list();cluster.groups <- list();sample.counts <- numeric(length(order))
    opts <- request$scdblfinder_arguments
    # Exact lookup is essential: R's $ would partially match dbr.per1k/dbr.sd
    # when dbr itself is absent, changing this downstream rate diagnostic.
    rate <- opts[["dbr",exact=TRUE]]
    per1k <- opts[["dbr.per1k",exact=TRUE]]
    if(is.null(per1k)) per1k <- 0.008
    fn <- function(n)get(n,asNamespace("scDblFinder"),inherits=FALSE)
    for(i in seq_along(order)) {
        label <- order[i];rows <- which(group==label);real <- observed[rows]
        # Original artificial row names can recur in another sample. Keep
        # them unchanged and identify rows by source group and model ordinal.
        stopifnot(!anyDuplicated(ids[rows]))
        th <- unname(group.thresholds[label]);sample.counts[i] <- sum(real)
        diagnostics <- c(FNR=fn(".FNR")(real,score[rows],th),
                         FDR=fn(".FDR")(real,score[rows],th),
                         FPR=fn(".FPR")(real,score[rows],th))
        stopifnot(all(is.finite(diagnostics)))
        groups[[i]] <- list(label=label,rows=I(rows),threshold=th,
                           observed_cells=sum(real),diagnostics=as.list(diagnostics))
        if(!is.null(result$cluster)) {
            cl <- droplevels(as.factor(result$cluster[rows[real]]))
            stopifnot(!anyNA(cl))
            sizes <- as.double(table(cl));k <- length(sizes)
            if(k*k>request$maximum_cluster_products)
                stop("Complete original cluster-product diagnostic exceeds declared capacity")
            # These are explicit numerical summaries of the retained result.
            # They do not reconstruct the original threshold-optimizer cost.
            expected <- getExpectedDoublets(cl,rate,only.heterotypic=TRUE,dbr.per1k=per1k)
            homotypic <- propHomotypic(cl)
            stopifnot(all(is.finite(expected)),is.finite(homotypic))
            cluster.groups[[length(cluster.groups)+1L]] <- list(group=label,
                original_rows=I(rows[real]),labels=I(as.character(cl)),
                level_order=I(levels(cl)),sizes=I(sizes),
                expected_heterotypic=I(as.double(expected)),homotypic=homotypic)
        }
    }
    global.rate <- fn(".gdbr")(result,rate,per1k)
    stopifnot(is.finite(global.rate))
    jsonlite::write_json(list(schema_version=1L,storage="FINITE_FLOAT64_LE",
        rows=n,observed_cells=length(original.ids),row_ids=I(ids),
        original_cell_ids=I(original.ids),fields=fields,groups=groups,
        source_row_identity="ORIGINAL_SAMPLE_GROUP_AND_MODEL_ROW_ORDINAL",
        cluster_groups=cluster.groups,sample_observed_counts=I(sample.counts),
        global_rate=global.rate,rate_per_thousand=per1k,
        original_classifier_comparison="score > threshold",
        diagnostic_comparison="score >= threshold",
        independent_raw_RDS_or_classifier_reconstruction=FALSE),
        file.path(out,"metadata.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
    invisible(list(rows=n,observed_cells=length(original.ids)))
}
