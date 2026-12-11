# SPDX-License-Identifier: GPL-3.0-or-later
# Replay selected original Figure 1 plots, retaining raw RGB hashes for every pixel.
suppressPackageStartupMessages(library(cytomapper))
suppressPackageStartupMessages(library(SpatialExperiment))
args <- commandArgs(TRUE)
if (!(length(args) %in% 3:5)) stop("Use study_cytomapper_reference.R STUDY_RDS_DIR Figure1.Rmd NEW_DIR [WORKERS [full|field|cohort]]")
scope <- if (length(args)==5L) match.arg(args[5],c("full","field","cohort")) else "full"
workers <- if (length(args)>=4L) as.integer(args[4]) else 1L
if (is.na(workers) || workers<1L || workers>8L) stop("Specify 1 to 8 workers")
if (.Platform$OS.type=="windows" && workers>1L) stop("Use one worker on Windows")
src <- normalizePath(args[1]); code <- normalizePath(args[2]); dest <- args[3]
stopifnot(!dir.exists(dest), dir.create(dest,recursive=TRUE))
if (digest::digest(file=code,algo="sha256")!="12294a81aa1d92a4c80a1c18dcff4334378c3d6b6f81823528a3a2c1520b3248")
    stop("Expected original Figure1.Rmd from c8074a59e2fd6497e4e613eb2b2f9ea4f2a85e3d")
inputs <- c(images_spe.rds="a5071868b19edd77350fbac36159cdbd",masks_spe.rds="ccde32a075760c01a2d08bfe7415d107",
            spe_TDLN_Mela.rds="aa6fd1495bad765d813ef2138e64d99e")
stopifnot(identical(unname(tools::md5sum(file.path(src,names(inputs)))),unname(inputs)))
lines <- readLines(code,warn=FALSE)
expr <- function(first,last) parse(text=lines[first:last])[[1L]]
spe <- readRDS(file.path(src,"spe_TDLN_Mela.rds"))
masks <- readRDS(file.path(src,"masks_spe.rds"))
images <- readRDS(file.path(src,"images_spe.rds"))
number <- eval(expr(334,334))
n_total <- ncol(spe)
cd <- colData(spe)
id <- as.character(cd$ID)
all_j <- eval(expr(857,921)[[3L]])
all_j <- as.character(all_j)
if (anyDuplicated(all_j) || anyNA(all_j)) stop("Invalid author ROI selection")
all_ids <- unique(c(number,all_j))
check_join <- function(roi) {
    sid <- unique(as.character(cd$sample_id[id==roi]))
    image_id <- as.character(mcols(images[roi])$sample_id)
    mask_id <- as.character(mcols(masks[roi])$sample_id)
    stopifnot(length(sid)==1L,identical(sid,image_id),identical(sid,mask_id))
}
invisible(lapply(all_ids,check_join))
writeLines(all_j,file.path(dest,"figure1j-rois.txt"))
rgb_sha <- function(image) digest::digest(writeBin(as.double(as.array(image)),raw(),size=8,endian="little"),algo="sha256",serialize=FALSE)
capture <- function(call,name,ids,environment=.GlobalEnv) {
    records <- list()
    call$return_images <- TRUE
    if (!(as.character(call[[1]]) %in% c("plotCells","plotPixels"))) stop("Expected a source plotting expression")
    rendered <- eval(call,envir=environment)$images
    stopifnot(length(rendered)==length(ids))
    for (k in seq_along(ids)) {
        values <- rendered[[k]]; shape <- dim(values)
        stopifnot(length(shape)==3L,shape[3]==3L,all(is.finite(values)))
        records[[length(records)+1L]] <- data.frame(panel=name,roi=ids[k],width=shape[1],height=shape[2],
                        rgb_values=prod(shape),sha256=rgb_sha(values))
    }
    do.call(rbind,records)
}
grDevices::pdf(NULL)
pair <- rbind(capture(expr(337,348),"fig1e-pixels",number),capture(expr(350,355),"fig1e-cells",number))
grDevices::dev.off()
utils::write.table(pair,file.path(dest,"fig1e-reference.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
# Lines 850-853 define the constant black outline for the Figure 1J cell plots.
eval(expr(850,850))
eval(expr(852,853))
fig1j <- as.list(expr(857,921)[[4L]])[-1L]
plots <- Filter(function(x) is.call(x) && as.character(x[[1]]) %in% c("plotCells","plotPixels"),fig1j)
names(plots) <- c("fig1j-cells","fig1j-distance","fig1j-overlay","fig1j-pixels","fig1j-CD8a","fig1j-CD11c","fig1j-CD68")
stopifnot(length(plots)==7L)
if (scope=="cohort") {
    # The original R functions derive default annotation colors from the full object.
    # Preserve every cell in its original order and every source-referenced annotation.
    variables <- unique(unlist(lapply(plots,function(call) {
        args <- as.list(call)[intersect(names(call),c("colour_by","outline_by","img_id","cell_id"))]
        unlist(lapply(args,eval,envir=.GlobalEnv),use.names=FALSE)
    })))
    fields <- unique(c("ID",intersect(variables,colnames(colData(spe)))))
    saved <- colData(spe)[,fields,drop=FALSE]
    projection <- spe[1L,]
    colData(projection) <- saved
    stopifnot(identical(colData(projection),saved),identical(colnames(projection),colnames(spe)),
              identical(metadata(projection)$color_vectors,metadata(spe)$color_vectors))
    spe <- projection
    pixel_calls <- Filter(function(call) as.character(call[[1]])=="plotPixels",plots)
    markers <- unique(unlist(lapply(pixel_calls,function(call) eval(call$colour_by,envir=.GlobalEnv))))
    stopifnot(setequal(markers,c("CD11c","CD8a","CD68")))
    show_images <- cytomapper::getChannels(images[all_j],markers)
    for (roi in all_j) {
        for (i in seq_along(markers)) {
            original <- images[[roi]][,,match(markers[i],channelNames(images))]
            selected <- show_images[[roi]][,,i]
            stopifnot(identical(as.numeric(original),as.numeric(selected)))
        }
    }
    images <- show_images
    masks <- masks[all_j]
    rm(saved,projection,cd,show_images,original,selected)
    gc()
}
draw_region <- function(roi) {
    # Source expressions use the variable number from the authors' for loop.
    context <- new.env(parent=.GlobalEnv)
    context$number <- roi
    if (scope=="field") {
        # Preserve the entire original field, including the original SPE assay rows and channels.
        selected <- which(!is.na(id) & id==roi)
        field <- spe[,selected]
        original_metadata <- colData(spe)[selected,,drop=FALSE]
        colData(field) <- original_metadata
        stopifnot(identical(colData(field),original_metadata),identical(colnames(field),colnames(spe)[selected]),
                  identical(metadata(field)$color_vectors,metadata(spe)$color_vectors))
        context$spe <- field
        context$masks <- masks[roi]
        context$images <- images[roi]
        stopifnot(identical(names(context$masks),roi),identical(names(context$images),roi),
                  identical(channelNames(context$images),channelNames(images)))
    }
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    values <- do.call(rbind,lapply(names(plots),function(panel) capture(plots[[panel]],panel,roi,context)))
    utils::write.table(values,file.path(dest,paste0("direct-",roi,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
    message("Rendered ",roi)
    values
}
parts <- parallel::mclapply(all_j,draw_region,mc.cores=workers,mc.preschedule=FALSE)
if (!all(vapply(parts,is.data.frame,logical(1)))) stop("One or more source renderings failed. Inspect the retained original worker messages.")
measurements <- rbind(pair,do.call(rbind,parts))
utils::write.table(measurements,file.path(dest,"reference.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
message(n_total," original cells, ",length(all_j)," Figure 1J ROIs and ",nrow(measurements)," original RGB rasters")
