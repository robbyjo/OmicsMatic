# Extract one complete field from the three author RDS files using base R.
# CytoImageList stores each EBImage array with x as its first dimension.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript study_extract_p040.R SOURCE_DIR NEW_EXPORT_DIR")
source_dir <- normalizePath(args[1])
out <- args[2]
if (file.exists(out)) stop("Select a new export directory")
dir.create(out, recursive = TRUE, mode = "0700")
roi <- "P001_1"
files <- c("masks_spe.rds", "images_spe.rds", "spe_TDLN_Mela.rds")
md5 <- c("ccde32a075760c01a2d08bfe7415d107", "a5071868b19edd77350fbac36159cdbd",
         "aa6fd1495bad765d813ef2138e64d99e")
stopifnot(identical(unname(tools::md5sum(file.path(source_dir, files))), md5))

read_image <- function(filename) {
  all_images <- readRDS(file.path(source_dir, filename))
  entries <- attr(all_images, "listData", exact = TRUE)
  stopifnot(length(entries) == 352L, sum(names(entries) == roi) == 1L)
  entries[[roi]]
}
mask <- read_image(files[1])
stopifnot(identical(attr(mask, "dim"), c(500L, 500L)), typeof(mask) == "integer")
attributes(mask) <- NULL
writeBin(mask, file.path(out, "labels-i32le.bin"), size = 4L, endian = "little")
rm(mask)
gc(verbose = FALSE)

img <- read_image(files[2])
dims <- attr(img, "dim")
markers <- attr(img, "dimnames")[[3]]
stopifnot(identical(dims, c(500L, 500L, 40L)), typeof(img) == "double",
          length(markers) == 40L, !anyDuplicated(markers))
attributes(img) <- NULL
writeBin(img, file.path(out, "image-f64le.bin"), size = 8L, endian = "little")
rm(img)
gc(verbose = FALSE)
writeLines(markers, file.path(out, "markers.txt"), useBytes = TRUE)

spe <- readRDS(file.path(source_dir, files[3]))
object_data <- attr(attr(spe, "colData"), "listData")
assays <- attr(attr(attr(spe, "assays"), "data"), "listData")
counts <- assays[["counts"]]
stopifnot(identical(dim(counts), c(40L, 870277L)), identical(rownames(counts), markers))
selected <- which(object_data[["Image.name"]] == roi)
stopifnot(length(selected) == 1626L, all(object_data[["ID"]][selected] == roi),
          !anyDuplicated(object_data[["ObjectNumber"]][selected]))
observed <- data.frame(ObjectNumber = object_data[["ObjectNumber"]][selected],
                       AreaShape_Area = object_data[["AreaShape_Area"]][selected],
                       t(counts[, selected, drop = FALSE]), check.names = FALSE)
options(digits = 17)
write.table(observed, file.path(out, "author-counts.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
shape_names <- c("ObjectNumber", "AreaShape_Area", "Neighbors_NumberOfNeighbors", "AreaShape_Eccentricity",
                 "AreaShape_MajorAxisLength", "AreaShape_MinorAxisLength", "AreaShape_MeanRadius")
shape <- as.data.frame(lapply(object_data[shape_names], function(column) column[selected]), check.names = FALSE)
write.table(shape, file.path(out, "author-shape.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
cat("Extracted", roi, "from 352 fields:", nrow(observed), "objects and", length(markers), "channels.\n")
