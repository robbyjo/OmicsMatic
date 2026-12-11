# SPDX-License-Identifier: GPL-3.0-or-later
# Select the published Figure 1J cohort and retain the original columns needed to draw labels.
suppressPackageStartupMessages(library(cytomapper))
suppressPackageStartupMessages(library(SpatialExperiment))
args <- commandArgs(TRUE)
if (length(args)!=2L) stop("Use prepare_cytomapper_series.R STUDY_RDS_DIR NEW_DIR")
src <- normalizePath(args[1]); dest <- args[2]
stopifnot(!dir.exists(dest),dir.create(dest,recursive=TRUE))
spe <- readRDS(file.path(src,"spe_TDLN_Mela.rds"))
cd <- colData(spe)
rois <- as.character(unique(spe$ID[spe$Location=="Paracortex" & spe$Group %in% c("S3_DF","S3_R")]))
stopifnot(length(rois)==59L, !anyNA(rois), !anyDuplicated(rois))
writeLines(rois,file.path(dest,"rois.txt"))
# plotCells and plotPixels consume these metadata fields and an original colour vector.
# Keep all source cells and the exact column types, including unused levels and NAs.
fields <- c("sample_id","ID","ObjectNumber","celltype_level1","Distance_to_CD8_DC_dyad_binned")
meta <- cd[,fields,drop=FALSE]
meta$outline <- "outline"
palettes <- metadata(spe)$color_vectors
palettes$outline <- c(outline="black")
labels <- SingleCellExperiment::SingleCellExperiment(
    assays=list(counts=matrix(numeric(),nrow=0L,ncol=ncol(spe))),
    colData=meta,metadata=list(color_vectors=palettes))
colnames(labels) <- colnames(spe)
for (f in fields) stopifnot(identical(colData(labels)[[f]],cd[[f]]))
saveRDS(labels,file.path(dest,"cells.rds"))
rm(spe,labels,meta,cd);gc()
masks <- readRDS(file.path(src,"masks_spe.rds"))
saveRDS(masks[rois],file.path(dest,"masks.rds"));rm(masks);gc()
images <- readRDS(file.path(src,"images_spe.rds"))
channels <- c("CD11c","CD8a","CD68")
slim <- cytomapper::getChannels(images[rois],channels)
stopifnot(identical(names(slim),rois),identical(as.character(channelNames(slim)),channels))
for (roi in rois) {
    from <- images[[roi]]
    to <- slim[[roi]]
    for (i in seq_along(channels)) stopifnot(identical(as.numeric(to[,,i]),as.numeric(from[,,match(channels[i],channelNames(images))])))
}
saveRDS(slim,file.path(dest,"images.rds"))
message(length(rois)," ROIs and all three original channels verified")
