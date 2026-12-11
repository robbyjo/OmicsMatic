# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 15L)
op <- args[[1]]; rois <- trimws(strsplit(args[[2]],",",fixed=TRUE)[[1L]])
mask_path <- args[[4]]; cell_path <- args[[5]]
need <- c("cytomapper", "EBImage", "S4Vectors", "SummarizedExperiment")
if (nzchar(cell_path)) need <- c(need, "SingleCellExperiment")
missing <- need[!vapply(need, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) {
    msg <- paste("Install the required Bioconductor packages in the selected R library:", paste(missing, collapse=", "))
    writeLines(msg,"missing.txt"); message(msg); quit(status=3L)
}
# Loading the package registers the CytoImageList methods for objects from disk.
suppressPackageStartupMessages(library(cytomapper))

select_image <- function(path, key) {
    obj <- readRDS(path)
    if (!is(obj, "CytoImageList")) stop("Expected a CytoImageList at ",path)
    ids <- if (key == "@names") names(obj) else {
        if (!(key %in% names(S4Vectors::mcols(obj)))) stop("Missing image metadata column: ",key)
        S4Vectors::mcols(obj)[[key]]
    }
    ix <- vapply(rois, function(roi) {
        hits <- which(!is.na(ids) & as.character(ids)==roi)
        if (length(hits)!=1L) stop("Expected one ROI ",roi," in ",path,"; found ",length(hits))
        hits[[1L]]
    }, integer(1))
    obj <- obj[ix]
    S4Vectors::mcols(obj)[[".omicsmatic_roi"]] <- rois
    obj
}
warn <- character()
withCallingHandlers({
    plot_args <- list(return_images=TRUE, img_id=".omicsmatic_roi")
    if (op=="plot-pixels") {
        plot_args$image <- select_image(args[[3]], args[[7]])
        channels <- trimws(strsplit(args[[6]], ",", fixed=TRUE)[[1]])
        if (!length(channels) || any(!nzchar(channels)) || anyDuplicated(channels)) stop("Supply distinct marker channels")
        plot_args$colour_by <- channels
        if (nzchar(args[[12]])) {
            style <- utils::read.delim(args[[12]], check.names=FALSE, stringsAsFactors=FALSE, comment.char="", quote="")
            cols <- c("marker","brightness","contrast","gamma","low_colour","high_colour")
            if (!all(cols %in% names(style)) || anyDuplicated(style$marker) || !all(channels %in% style$marker)) stop("Pixel style must supply one row for each selected marker")
            style <- style[match(channels,style$marker),,drop=FALSE]
            if (!all(vapply(style[cols[2:4]],is.numeric,logical(1))) || any(!is.finite(as.matrix(style[cols[2:4]])))) stop("Invalid brightness, contrast or gamma")
            plot_args$bcg <- setNames(lapply(seq_len(nrow(style)),function(i) as.numeric(unlist(style[i,cols[2:4]]))),style$marker)
            plot_args$colour <- setNames(lapply(seq_len(nrow(style)),function(i) c(style$low_colour[i],style$high_colour[i])),style$marker)
        }
    }
    n_cells <- rep(NA_integer_,length(rois))
    if (nzchar(mask_path)) {
        plot_args$mask <- select_image(mask_path, args[[8]])
        object <- readRDS(cell_path)
        if (!is(object, "SingleCellExperiment")) stop("Supply a SingleCellExperiment or SpatialExperiment")
        keys <- args[9:11]
        cd <- SummarizedExperiment::colData(object)
        if (any(!keys %in% names(cd))) stop("Absent cell metadata fields: ",paste(setdiff(keys,names(cd)),collapse=", "))
        ids <- as.character(cd[[keys[1]]])
        n_cells <- vapply(rois,function(roi) sum(!is.na(ids) & ids==roi),integer(1))
        if (any(n_cells==0)) stop("Missing cells for ROI(s): ",paste(rois[n_cells==0],collapse=", "))
        SummarizedExperiment::colData(object)[[".omicsmatic_roi"]] <- ids
        plot_args$object <- object
        plot_args$img_id <- ".omicsmatic_roi"
        plot_args$cell_id <- keys[2]
        if (op=="plot-cells") {
            plot_args$colour_by <- keys[3]
            assays <- SummarizedExperiment::assayNames(object)
            if (length(assays)) plot_args$exprs_values <- assays[1]
            if (nzchar(args[[14]])) {
                if (!(args[[14]] %in% names(cd))) stop("Missing outline metadata field: ",args[[14]])
                plot_args$outline_by <- args[[14]]
            }
        } else plot_args$outline_by <- keys[3]
        if (nzchar(args[[13]])) {
            palette_spec <- strsplit(args[[13]],":",fixed=TRUE)[[1]]
            if (!length(palette_spec) || length(palette_spec)>2L) stop("Use metadata key or metadata key:variable[,variable]")
            vectors <- S4Vectors::metadata(object)[[palette_spec[1]]]
            variables <- unique(c(keys[3],plot_args$outline_by))
            if (length(palette_spec)==2L) {
                requested <- strsplit(palette_spec[2],",",fixed=TRUE)[[1]]
                if (!length(requested) || anyDuplicated(requested) || any(!requested %in% variables)) stop("Invalid palette variable list")
                variables <- requested
            }
            if (!all(variables %in% names(vectors))) stop("Named cell palette missing under metadata key ",args[[13]])
            if (any(variables %in% names(plot_args$colour))) stop("Marker and phenotype palette names overlap")
            plot_args$colour <- c(plot_args$colour,vectors[variables])
        }
    }
    grDevices::pdf("panel.pdf", width=8, height=8)
    if (length(rois)>1L) dir.create("images")
    render <- function(values) do.call(if (op=="plot-cells") cytomapper::plotCells else cytomapper::plotPixels, values)$images
    render_one <- function(i) {
        values <- plot_args
        if (!is.null(values$image)) values$image <- values$image[i]
        if (!is.null(values$mask)) values$mask <- values$mask[i]
        rendered <- render(values)
        if (length(rendered)!=1L) stop("Expected one independently rendered ROI")
        rendered[[1L]]
    }
    save_one <- function(image,i) {
        values <- as.array(image); shape <- dim(values)
        if (length(shape)!=3L || shape[3]!=3L || any(!is.finite(values))) stop("Expected a finite RGB raster")
        prefix <- if (length(rois)==1L) "image" else sprintf("images/%04d",i)
        saveRDS(values,paste0(prefix,".rds"))
        EBImage::writeImage(image,paste0(prefix,".png"))
        data.frame(operation=op,roi=rois[i],image_prefix=prefix,width=shape[1],height=shape[2],planes=shape[3],cells=n_cells[i],
                   cytomapper=as.character(utils::packageVersion("cytomapper")),
                   EBImage=as.character(utils::packageVersion("EBImage")),R=as.character(getRversion()),roi_mode=args[15])
    }
    info <- tryCatch({
        if (args[15]=="separate") {
            lapply(seq_along(rois),function(i) save_one(render_one(i),i))
        } else {
            rendered <- render(plot_args)
            if (length(rendered)!=length(rois)) stop("Unexpected count of rendered images")
            lapply(seq_along(rois),function(i) save_one(rendered[[i]],i))
        }
    },finally=grDevices::dev.off())
    utils::write.table(do.call(rbind,info),"runtime.tsv",sep="\t",quote=FALSE,row.names=FALSE)
}, warning=function(w) { warn <<- unique(c(warn,conditionMessage(w))) })
if (length(warn)) writeLines(warn, "upstream-warnings.txt")
