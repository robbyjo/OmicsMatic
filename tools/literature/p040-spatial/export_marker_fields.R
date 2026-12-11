# Export the study's segmented human fields and independently aggregate each marker from the released pixels.
suppressPackageStartupMessages(library(SpatialExperiment))
suppressPackageStartupMessages(library(cytomapper))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 3L) stop("Usage: Rscript export_marker_fields.R RDS_DIRECTORY NEW_DIRECTORY ROI_ID [ROI_ID ...]")
base <- args[1L]; out <- args[2L]; wanted <- args[-c(1L,2L)]
if (!dir.create(out, recursive=FALSE)) stop("Choose a fresh export directory")
spe <- readRDS(file.path(base,"spe_TDLN_Mela.rds"))
images <- readRDS(file.path(base,"images_spe.rds"))
masks <- readRDS(file.path(base,"masks_spe.rds"))
stopifnot(all(wanted %in% names(images)), all(wanted %in% names(masks)), !anyDuplicated(wanted))
markers <- channelNames(images)
stopifnot(length(markers)>0, !anyDuplicated(markers))
cd <- colData(spe)
rows <- list()
for (roi in wanted) {
    field <- file.path(out,roi); dir.create(field)
    mask <- as.array(masks[[roi]]); img <- as.array(images[[roi]])
    stopifnot(all(dim(mask)[1:2] == dim(img)[1:2]), length(mask)==prod(dim(img)[1:2]), dim(img)[3L]==length(markers))
    ids <- as.integer(mask)
    stopifnot(!anyNA(ids), all(ids>=0L), all(as.double(mask)==ids))
    keep <- as.character(cd$ID)==roi
    labels <- data.table(cell_id=as.integer(cd$ObjectNumber[keep]),phenotype=as.character(cd$celltype_level1[keep]))
    stopifnot(nrow(labels)>0L,!anyDuplicated(labels$cell_id), all(labels$cell_id>0L))
    fwrite(labels,file.path(field,"labels.tsv"),sep="\t",quote=FALSE)
    writeBin(ids,file.path(field,"mask.i32"),size=4L,endian="little")
    dims <- c(width=dim(img)[1L],height=dim(img)[2L])
    nz <- ids>0L
    pixels <- data.table(cell_id=ids[nz])
    reference <- vector("list",length(markers))
    layout <- data.table(marker=markers,file=sprintf("ch%03d.f64",seq_along(markers)),width=dims["width"],height=dims["height"])
    for (j in seq_along(markers)) {
        a <- as.double(img[,,j])
        if (any(!is.finite(a))) stop(paste("Nonfinite source pixels in",roi,markers[j]))
        # Preserve the deposited double values exactly in the floating-point TIFF input.
        bits <- writeBin(a,raw(),size=8L,endian="little")
        writeBin(bits,file.path(field,layout$file[j]))
        pixels[,value:=a[nz]]
        x <- pixels[,.(pixels=.N,mean=mean(value),median=median(value)),by=cell_id]
        x[,marker:=markers[j]]
        reference[[j]] <- x
    }
    ref <- rbindlist(reference)
    ref[,phenotype:=labels$phenotype[match(cell_id,labels$cell_id)]]
    fwrite(ref,file.path(field,"expected.tsv"),sep="\t",quote=FALSE,na="NA")
    fwrite(layout,file.path(field,"layout.tsv"),sep="\t",quote=FALSE)
    rows[[roi]] <- list(roi=roi,width=unname(dims["width"]),height=unname(dims["height"]),
                        channels=length(markers),objects=uniqueN(ids[nz]),annotated=nrow(labels),
                        unlabelled_mask_objects=length(setdiff(unique(ids[nz]),labels$cell_id)),
                        annotation_only_ids=length(setdiff(labels$cell_id,unique(ids[nz]))),
                        foreground_pixels=sum(nz),object_marker_rows=nrow(ref))
}
jsonlite::write_json(rows,file.path(out,"fields.json"),auto_unbox=TRUE,pretty=TRUE)
