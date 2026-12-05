# Original dmcable/spacexr RCTD using its SpatialRNA and Reference S4 interfaces.
argv <- commandArgs(TRUE)
out <- argv[[1]]
pairs <- argv[-1L]
opt <- as.list(setNames(pairs[seq(2L,length(pairs),2L)],pairs[seq(1L,length(pairs),2L)]))
setwd(out)
fail <- function(code, reason) {
    writeLines(reason, "diagnostic.txt")
    quit(save="no", status=code)
}
if (!is.null(opt[["r-library"]])) .libPaths(c(opt[["r-library"]],.libPaths()))
for (pkg in c("spacexr","Matrix","jsonlite")) {
    if (!requireNamespace(pkg, quietly=TRUE)) fail(3L, paste("Unable to load R package",pkg))
}
version <- as.character(packageVersion("spacexr"))
expected_api <- c("SpatialRNA","Reference","create.RCTD","run.RCTD")
if (version!="2.2.1" || !all(expected_api %in% getNamespaceExports("spacexr")))
    fail(3L,paste("This run requires the original dmcable/spacexr 2.2.1 RCTD API. Loaded version",version))
# The original package uses unqualified Matrix generics in functions reachable from run.RCTD.
suppressPackageStartupMessages(library(spacexr))

check_ids <- function(x, role) {
    if (is.null(x) || !length(x) || anyNA(x) || any(!nzchar(x)) || any(grepl("[\t\r\n]",x)) || anyDuplicated(x))
        stop("Provide unique nonempty ",role," identifiers, without tabs or newlines.")
    x
}

number_column <- function(x, name) {
    y <- suppressWarnings(as.numeric(x))
    if (any(!is.finite(y))) stop("Expected finite numeric values in ",name)
    y
}

read_axis <- function(path, name) check_ids(readLines(path,warn=FALSE),name)

read_counts <- function(side) {
    path <- opt[[paste0(side,"-counts")]]
    if (identical(opt[[paste0(side,"-format")]],"mtx")) {
        con <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
        on.exit(close(con))
        x <- methods::as(methods::as(Matrix::readMM(con),"generalMatrix"),"CsparseMatrix")
        genes <- read_axis(opt[[paste0(side,"-features")]],paste(side,"gene"))
        cells <- read_axis(opt[[paste0(side,"-barcodes")]],paste(side,"barcode"))
        if (!identical(dim(x),c(length(genes),length(cells)))) stop(side," Matrix Market dimensions differ from the axis files.")
        if (!inherits(x,"dgCMatrix")) stop("Supply numeric Matrix Market counts.")
        dimnames(x) <- list(genes,cells)
        values <- x@x
    } else {
        con <- if (endsWith(path,".gz")) gzfile(path,"rt") else file(path,"rt")
        header <- tryCatch(readLines(con,n=1L,warn=FALSE),finally=close(con))
        if (!length(header)) stop("Empty count table: ",path)
        fields <- strsplit(paste0(header,"\tEND"),"\t",fixed=TRUE)[[1]]
        samples <- check_ids(fields[-c(1,length(fields))],paste(side,"barcode"))
        table <- utils::read.delim(path,header=TRUE,sep="\t",quote="",comment.char="",row.names=1,check.names=FALSE,
                                   na.strings=character(),colClasses=c("character",rep("numeric",length(samples))))
        x <- as.matrix(table)
        if (!identical(colnames(x),samples)) stop("Count header and numeric columns differ in ",side)
        check_ids(rownames(x),paste(side,"gene"))
        values <- x
    }
    if (!length(values) || any(!is.finite(values)) || any(values<0) || any(values!=floor(values)))
        stop("Supply finite, nonnegative integer UMI counts for ",side)
    x
}

read_metadata <- function(key, columns, ids) {
    tab <- read.delim(opt[[key]],header=TRUE,sep="\t",quote="",comment.char="",na.strings=character(),
                      colClasses="character",check.names=FALSE)
    if (!identical(names(tab),columns)) stop("Expected these ordered columns in --",key,": ",paste(columns,collapse=", "))
    axis <- check_ids(tab[[1]],columns[[1]])
    if (!setequal(axis,ids)) stop("Barcode set differs between counts and --",key)
    tab[match(ids,axis),,drop=FALSE]
}

construct <- function(side) {
    rds <- opt[[paste0(side,"-rds")]]
    reference <- side=="reference"
    if (!is.null(rds)) {
        x <- readRDS(rds)
        expected <- if (reference) "Reference" else "SpatialRNA"
        if (!methods::is(x,expected)) stop("Supply an original spacexr ",expected," RDS for --",side,"-rds.")
        methods::validObject(x)
        check_ids(rownames(x@counts),paste(side,"gene"))
        check_ids(colnames(x@counts),paste(side,"barcode"))
        return(list(object=x, input_ids=colnames(x@counts), input_genes=nrow(x@counts)))
    }
    x <- read_counts(side)
    ids <- colnames(x)
    first <- if (reference) "cell_id" else "spot_id"
    umi_key <- paste0(side,"-umi")
    umi <- NULL
    if (!is.null(opt[[umi_key]])) {
        values <- number_column(read_metadata(umi_key,c(first,"umi"),ids)$umi,umi_key)
        if (any(values < 0) || any(values != floor(values))) stop("Supply nonnegative integer UMI totals.")
        umi <- setNames(values,ids)
    }
    if (reference) {
        labels <- read_metadata("cell-types",c(first,"cell_type"),ids)$cell_type
        if (any(!nzchar(labels))) stop("Reference cell-type labels must be nonempty.")
        levels_file <- opt[["cell-type-levels"]]
        types <- if (is.null(levels_file)) factor(labels) else {
            order <- read_axis(levels_file,"reference cell-type level")
            if (!setequal(order,labels)) stop("Reference cell-type levels must match the distinct labels in --cell-types.")
            factor(labels,levels=order)
        }
        names(types) <- ids
        object <- spacexr::Reference(counts=x,cell_types=types,nUMI=umi)
    } else {
        tab <- read_metadata("coordinates",c(first,"x","y"),ids)
        coords <- data.frame(x=number_column(tab$x,"x"),y=number_column(tab$y,"y"),row.names=ids)
        object <- spacexr::SpatialRNA(coords=coords,counts=x,nUMI=umi)
    }
    list(object=object,input_ids=ids,input_genes=nrow(x))
}

export_table <- function(table, path) {
    spot <- check_ids(rownames(table),"fitted spot")
    result <- data.frame(spot_id=spot,as.data.frame(table,check.names=FALSE),check.names=FALSE)
    utils::write.table(result,file=path,sep="\t",quote=FALSE,row.names=FALSE,col.names=TRUE,na="NA")
}
warnings_seen <- character()
analyze <- function() {
    if (!is.null(opt$seed)) set.seed(as.integer(opt$seed))
    spatial <- construct("spatial")
    reference <- construct("reference")
    # Initialize model RNG at the same point for ready-made and newly constructed inputs.
    if (!is.null(opt$seed)) set.seed(as.integer(opt$seed))
    mapping <- c(cores="max_cores","umi-min"="UMI_min","umi-max"="UMI_max","umi-min-sigma"="UMI_min_sigma",
                 "counts-min"="counts_MIN","min-cells-per-type"="CELL_MIN_INSTANCE","gene-cutoff"="gene_cutoff",
                 "fc-cutoff"="fc_cutoff","gene-cutoff-reg"="gene_cutoff_reg","fc-cutoff-reg"="fc_cutoff_reg")
    supplied <- list()
    for (name in intersect(names(mapping),names(opt))) supplied[[mapping[[name]]]] <- as.numeric(opt[[name]])
    fit <- do.call(spacexr::create.RCTD,c(list(spatialRNA=spatial$object,reference=reference$object),supplied))
    fit <- spacexr::run.RCTD(fit,doublet_mode=opt$mode)
    weights <- as.matrix(fit@results$weights)
    spots <- check_ids(rownames(weights),"fitted spot")
    check_ids(colnames(weights),"fitted cell-type")
    if (!identical(spots,colnames(fit@spatialRNA@counts)) || !all(spots %in% spatial$input_ids))
        stop("Original fitted spots and weight rows disagree.")
    if (any(!is.finite(weights)) || any(weights<0)) stop("Original model returned nonfinite or negative weights.")
    export_table(weights,"weights.tsv")
    status <- setNames(rep("filtered_by_original",length(spatial$input_ids)),spatial$input_ids)
    status[spots] <- "fitted"
    if (opt$mode=="doublet") {
        classes <- fit@results$results_df
        two <- as.matrix(fit@results$weights_doublet)
        if (!identical(rownames(classes),spots) || !identical(rownames(two),spots) || ncol(two)!=2L)
            stop("Original doublet classifications, weights and fitted spot IDs disagree.")
        export_table(classes,"classifications.tsv")
        export_table(two,"two-type-weights.tsv")
        status[spots] <- as.character(classes$spot_class)
        rejected <- sum(status[spots]=="reject",na.rm=TRUE)
        if (rejected>0L) warning(rejected," fitted spots were classified as reject by original spacexr. Inspect classifications.tsv before using their weights.")
    }
    dropped <- length(setdiff(spatial$input_ids,spots))
    if (dropped) warning(dropped," spatial spots were filtered by original spacexr. Inspect spot-status.tsv, UMI totals and model thresholds.")
    utils::write.table(data.frame(spot_id=names(status),status=unname(status)),"spot-status.tsv",sep="\t",quote=FALSE,row.names=FALSE)
    saveRDS(fit,"fitted.rds")
    jsonlite::write_json(list(package="spacexr",version=version,R=R.version.string,mode=opt$mode,
                              seed=if (is.null(opt$seed)) NULL else as.integer(opt$seed),rng=I(RNGkind()),
                              supplied_create_options=supplied,config=fit@config,
                              spatial_genes=spatial$input_genes,input_spots=length(spatial$input_ids),fitted_spots=length(spots),
                              reference_genes=reference$input_genes,input_reference_cells=length(reference$input_ids),
                              constructed_reference_cells=ncol(reference$object@counts),cell_types=I(colnames(weights)),
                              status_counts=as.list(table(status)),weight_row_sum_range=I(range(rowSums(weights)))),
                         "runtime.json",pretty=TRUE,auto_unbox=TRUE,null="null",digits=16)
}
tryCatch(withCallingHandlers(analyze(),warning=function(w) {
    warnings_seen <<- unique(c(warnings_seen,conditionMessage(w)))
}),error=function(e) fail(2L,conditionMessage(e)))
if (length(warnings_seen))
    writeLines(c("# RCTD warnings and required actions","",warnings_seen,"",
                 "Review native warnings and fitted spot status before interpreting cell-type weights."),"WARNINGS.md")
