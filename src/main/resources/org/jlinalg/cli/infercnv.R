# Run the selected original inferCNV release. Keep its native fitted object and HMM outputs.
argv <- commandArgs(TRUE)
out <- argv[[1]]
pairs <- argv[-1]
opt <- as.list(setNames(pairs[seq(2, length(pairs), 2)], pairs[seq(1, length(pairs), 2)]))
setwd(out)
fail <- function(code, message) {
    writeLines(message, "diagnostic.txt")
    quit(save="no", status=code)
}
if (!is.null(opt[["r-library"]])) .libPaths(c(opt[["r-library"]], .libPaths()))
for (pkg in c("infercnv", "jsonlite", "Matrix")) {
    if (!requireNamespace(pkg, quietly=TRUE))
        fail(3L, paste("Unable to load R package", pkg, "in this environment."))
}
version <- as.character(utils::packageVersion("infercnv"))
if (version != opt$edition)
    fail(3L, sprintf("Selected infercnv %s, but this R environment loaded %s.", opt$edition, version))

labels <- function(path, role) {
    values <- readLines(path, warn=FALSE)
    if (!length(values) || any(!nzchar(values)) || any(grepl("\t", values, fixed=TRUE)) || anyDuplicated(values))
        stop("Supply unique nonempty ", role, " values, one per line, in ", path)
    values
}

read_counts <- function() {
    if (opt$format == "mtx") {
        con <- if (endsWith(opt$counts, ".gz")) gzfile(opt$counts, "rt") else file(opt$counts, "rt")
        on.exit(close(con))
        counts <- methods::as(methods::as(Matrix::readMM(con), "generalMatrix"), "CsparseMatrix")
        genes <- labels(opt$features, "gene")
        cells <- labels(opt$cells, "cell")
        if (!identical(dim(counts), c(length(genes), length(cells))))
            stop("Matrix Market dimensions disagree with the ordered gene and cell files.")
        if (!inherits(counts, "dgCMatrix")) stop("Supply a numeric Matrix Market count matrix.")
        dimnames(counts) <- list(genes, cells)
        measured <- counts@x
    } else {
        counts <- as.matrix(utils::read.table(opt$counts, header=TRUE, row.names=1, check.names=FALSE,
                                               sep="\t", comment.char="", quote=""))
        measured <- counts
    }
    if (!is.numeric(measured) || anyNA(measured) || any(!is.finite(measured)) || any(measured < 0))
        stop("Supply finite nonnegative measured counts.")
    if (any(dim(counts) == 0L) || any(vapply(dimnames(counts), function(x)
            any(!nzchar(x)) || anyDuplicated(x) > 0L, logical(1))))
        stop("Supply a nonempty matrix with unique gene and cell identifiers.")
    counts
}

run_names <- c(cutoff="cutoff", "cluster-by-groups"="cluster_by_groups", denoise="denoise",
               hmm="HMM", "hmm-type"="HMM_type", threads="num_threads", "window-length"="window_length",
               "analysis-mode"="analysis_mode", "min-cells-per-gene"="min_cells_per_gene",
               "bayes-max-p-normal"="BayesMaxPNormal", "no-plot"="no_plot")

run_args <- function() {
    supplied <- list()
    for (key in intersect(names(run_names), names(opt))) {
        target <- run_names[[key]]
        if (!target %in% names(formals(infercnv::run)))
            stop("infercnv ", version, " does not support --", key, ". Omit the option or select a compatible release.")
        value <- opt[[key]]
        supplied[[target]] <- if (key %in% c("cluster-by-groups", "denoise", "hmm", "no-plot")) {
            identical(value, "true")
        } else if (key %in% c("threads", "min-cells-per-gene", "window-length")) {
            as.integer(value)
        } else if (key %in% c("cutoff", "bayes-max-p-normal")) {
            as.numeric(value)
        } else value
    }
    supplied
}

membership <- function(fit) {
    ids <- colnames(fit@expr.data)
    result <- data.frame(cell=ids, role=rep(NA_character_, length(ids)), group=NA_character_, stringsAsFactors=FALSE)
    assign_groups <- function(groups, role, result) {
        for (name in names(groups)) {
            idx <- groups[[name]]
            if (anyNA(idx) || any(idx < 1L | idx > length(ids)) || anyDuplicated(idx) ||
                any(!is.na(result$role[idx]))) stop("Invalid indices in fitted ", role, " groups.")
            result$role[idx] <- role
            result$group[idx] <- name
        }
        result
    }
    result <- assign_groups(fit@reference_grouped_cell_indices, "reference", result)
    result <- assign_groups(fit@observation_grouped_cell_indices, "observation", result)
    if (anyNA(result)) stop("Some fitted cells have no original group assignment.")
    result
}

# Export in blocks to avoid duplicating the entire fitted expression matrix.
export_expression <- function(x) {
    con <- gzfile("expression.tsv.gz", "wt")
    on.exit(close(con))
    writeLines(paste(c("gene", colnames(x)), collapse="\t"), con)
    for (first in seq.int(1L, nrow(x), 256L)) {
        ix <- first:min(first + 255L, nrow(x))
        utils::write.table(as.matrix(x[ix,,drop=FALSE]), con, sep="\t", quote=FALSE, col.names=FALSE)
    }
}

run_analysis <- function() {
    supplied <- run_args()
    if (!is.null(opt$scipen)) options(scipen=as.integer(opt$scipen))
    if (!is.null(opt$seed)) set.seed(as.integer(opt$seed))
    counts <- read_counts()
    input_dim <- dim(counts)
    refs <- if (!is.null(opt[["reference-groups"]])) labels(opt[["reference-groups"]], "reference group") else NULL
    object <- infercnv::CreateInfercnvObject(raw_counts_matrix=counts, gene_order_file=opt[["gene-order"]],
                                             annotations_file=opt$annotations, ref_group_names=refs)
    if (!all(refs %in% names(object@reference_grouped_cell_indices)))
        stop("At least one requested reference group has no eligible cells. Check annotation labels and count filtering.")
    rm(counts)
    fit <- do.call(infercnv::run, c(list(infercnv_obj=object, out_dir="upstream"), supplied))
    if (!inherits(fit, "infercnv") || any(dim(fit@expr.data) == 0L))
        stop("The original package did not return a populated infercnv object.")
    if (!file.exists("upstream/run.final.infercnv_obj")) saveRDS(fit, "upstream/run.final.infercnv_obj")
    cells <- membership(fit)
    genes <- fit@gene_order
    if (!identical(rownames(genes), rownames(fit@expr.data))) stop("Fitted gene positions and matrix rows disagree.")
    write_tsv <- function(x, path)
        utils::write.table(x, path, sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
    write_tsv(cells, "cells.tsv")
    write_tsv(data.frame(gene=rownames(genes), genes, check.names=FALSE), "genes.tsv")
    if (identical(opt[["export-expression"]], "true")) export_expression(fit@expr.data)
    native <- list.files("upstream", recursive=TRUE)
    region_files <- grep("pred_cnv_regions\\.dat$", native, value=TRUE)
    regions <- vapply(region_files, function(path) {
        nrow(utils::read.delim(file.path("upstream", path), check.names=FALSE))
    }, integer(1))
    if (isTRUE(supplied$HMM) && (!length(region_files) || !any(regions > 0L)))
        warning("HMM was requested and no populated original pred_cnv_regions.dat was produced. Inspect upstream outputs and infercnv.log before interpreting absence of calls.")
    defaults <- lapply(formals(infercnv::run)[intersect(unname(run_names), names(formals(infercnv::run)))],
                       function(x) paste(deparse(x), collapse=" "))
    jsonlite::write_json(list(infercnv=version, R=R.version.string, reference_groups=I(as.character(refs)),
                             baseline=if (is.null(refs)) "all cells" else "named reference groups",
                             scipen=getOption("scipen"), seed=if (is.null(opt$seed)) NULL else as.integer(opt$seed),
                             supplied_run_arguments=supplied, original_formal_defaults=defaults,
                             raw_genes=input_dim[1], raw_cells=input_dim[2], fitted_genes=nrow(genes),
                             fitted_cells=nrow(cells), hmm_region_tables=I(region_files),
                             hmm_table_data_rows=I(unname(regions))), "runtime.json",
                         auto_unbox=TRUE, pretty=TRUE, null="null")
}

warnings_seen <- character()
tryCatch(withCallingHandlers(run_analysis(), warning=function(w) {
    warnings_seen <<- unique(c(warnings_seen, conditionMessage(w)))
}), error=function(e) fail(2L, conditionMessage(e)))
if (length(warnings_seen))
    writeLines(c("# inferCNV warnings and required actions", "", warnings_seen, "",
                 "Review the affected groups and original diagnostics in infercnv.log before interpreting copy-number estimates."),
               "WARNINGS.md")
