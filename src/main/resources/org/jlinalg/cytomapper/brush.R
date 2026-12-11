# SPDX-License-Identifier: GPL-3.0-or-later
# Execute the same rectangular brush calculation used by cytomapperShiny.
args <- commandArgs(trailingOnly = TRUE)
fail <- function(message, code = 2L) {
    cat(if (code == 3L) "SKIP3." else "FAIL2.", message, "\n", file = stderr())
    quit(status = code, save = "no")
}
write_tsv <- function(data, name, out) {
    write.table(data, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
run <- function(args) {
    if (length(args) != 11L) stop("Supply object.rds, image ID column, ROI, assay, x and y marker names, four bounds, and output directory.")
    object_path <- args[[1]]
    image_column <- args[[2]]
    roi <- args[[3]]
    assay_name <- args[[4]]
    markers <- args[5:6]
    bounds <- suppressWarnings(as.numeric(args[7:10]))
    if (any(!is.finite(bounds)) || bounds[1] > bounds[2] || bounds[3] > bounds[4]) stop("Supply two ordered finite bounds for each marker.")
    if (any(!nzchar(markers)) || anyDuplicated(markers) || "sample" %in% markers) stop("Use two distinct marker names other than the Shiny sample field.")
    if (!file.exists(object_path)) fail("Supply a local SingleCellExperiment or SpatialExperiment RDS.", 3L)
    needed <- c("cytomapper","SingleCellExperiment","SummarizedExperiment","S4Vectors","shiny")
    absent <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
    if (length(absent)) fail(paste("Install the required R packages:", paste(absent, collapse = ", ")), 3L)
    helper <- get0(".brushObject", envir = asNamespace("cytomapper"), inherits = FALSE)
    if (!is.function(helper) || !identical(names(formals(helper)), c("input","session","objValues","iter")))
        fail("Install a compatible cytomapper release exposing the original Shiny brush server. Version 1.22.0 was tested.", 3L)
    if (any(grepl("[\t\r\n]", c(roi, markers, assay_name, image_column)))) stop("Input names must be representable in a TSV field.")
    obj <- readRDS(object_path)
    if (!methods::is(obj,"SingleCellExperiment")) stop("Supply an original SingleCellExperiment or SpatialExperiment.")
    cd <- SummarizedExperiment::colData(obj)
    if (!(image_column %in% colnames(cd))) stop("The image ID column is absent from colData.")
    rows <- as.character(cd[[image_column]])
    keep <- !is.na(rows) & rows == roi
    if (!any(keep)) stop("No cells match the supplied ROI identifier.")
    obj <- obj[,keep]
    ids <- colnames(obj)
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) || any(grepl("[\t\r\n]",ids)))
        stop("Supply unique, nonempty cell column names for this ROI.")
    if (!(assay_name %in% SummarizedExperiment::assayNames(obj))) stop("The requested expression assay is unavailable.")
    feature_names <- rownames(obj)
    if (any(vapply(markers, function(n) sum(feature_names == n, na.rm = TRUE) != 1L, logical(1))))
        stop("Each requested marker must appear exactly once among the assay row names.")
    expression <- SummarizedExperiment::assay(obj, assay_name)[markers,,drop=FALSE]
    x <- as.numeric(expression[1,]); y <- as.numeric(expression[2,])
    brush <- list(xmin = bounds[1], xmax = bounds[2], ymin = bounds[3], ymax = bounds[4],
                  mapping = list(x = markers[1], y = markers[2]), direction = "xy")
    state <- shiny::reactiveValues(object1 = obj)
    selected <- shiny::isolate({
        helper(input = list(assay = assay_name, sample = roi, plot_brush1 = brush),
               session = NULL, objValues = state, iter = 1L)
        state$object2
    })
    chosen <- if (is.null(selected)) character(0) else colnames(selected)
    if (anyDuplicated(chosen) || !all(chosen %in% ids)) stop("The original gate returned unexpected cell identifiers.")
    bound_source <- "requested_empty_gate"
    if (!is.null(selected)) {
        recorded <- S4Vectors::metadata(selected)$cytomapper_gate_1
        if (!identical(recorded$exprs_values, assay_name) || !identical(recorded$img_id, roi) ||
            !identical(rownames(recorded$gate), markers) || !identical(as.numeric(t(recorded$gate)), bounds))
            stop("The gate metadata returned by cytomapper differ from the requested brush.")
        bound_source <- "upstream_metadata"
    }
    out <- args[[11]]
    if (!dir.exists(out) && !dir.create(out, recursive = TRUE)) stop("Could not create the output directory.")
    files <- c("gate.tsv","selected.tsv","bounds.tsv","gate-metadata.tsv")
    if (any(file.exists(file.path(out,files)))) stop("Choose a fresh output directory.")
    options(digits=17)
    write_tsv(data.frame(cell_id=ids,x=x,y=y,selected=ids %in% chosen),files[1],out)
    write_tsv(data.frame(cell_id=chosen),files[2],out)
    write_tsv(data.frame(marker=markers,min=args[c(7,9)],max=args[c(8,10)],source=bound_source),files[3],out)
    write_tsv(data.frame(package="cytomapper",version=as.character(utils::packageVersion("cytomapper")),
                         image_id_column=image_column,roi=roi,assay=assay_name,cells=length(ids),selected=length(chosen)),
              files[4],out)
}
tryCatch(run(args),error=function(e) fail(conditionMessage(e)))
