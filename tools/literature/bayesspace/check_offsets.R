# Twelve technical image IDs exercise the complete first row and cross-row offsets for both layouts.
suppressPackageStartupMessages(library(SingleCellExperiment))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
sce <- readRDS(args[1])
r <- args[2]; lib <- args[3]
sce$image_id <- paste0(sce$Sample,"_",ave(seq_len(ncol(sce)), sce$Sample, FUN=function(i) (rank(sce$row[i],ties.method="first")-1)%/%32))
images <- unique(sce$image_id)
stopifnot(length(images)==12,all(table(sce$image_id)==32))
saveRDS(sce,"offset-input.rds")
checks <- list()
for (profile in c("joint-human","joint-mouse")) {
    width <- if (profile=="joint-human") 4L else 8L
    dest <- paste0("offset-",profile)
    status <- system2("java",c("-jar","omicsmatic.jar","bayesspace","--profile",profile,"--input","offset-input.rds",
        "--image-field","image_id","--rscript",r,"--library",lib,"--clusters","5","--iterations","300",
        "--burn-in","100","--out",dest))
    stopifnot(status==0)
    tbl <- read.delim(file.path(dest,"results","clusters.tsv"))
    for (i in seq_along(images)) {
        sel <- which(sce$image_id==images[i])
        stopifnot(all(tbl$row[sel]-sce$row[sel]==100L*ceiling(i/width)),
            all(tbl$col[sel]-sce$col[sel]==150L*((i-1L)%%width+1L)))
    }
    stopifnot(identical(tbl$sample,sce$Sample),identical(tbl$image,sce$image_id),identical(tbl$spot,colnames(sce)))
    checks[[profile]] <- list(checked_spots=nrow(tbl),technical_images=length(images),biological_batches=length(unique(sce$Sample)),
        occupied_grid_rows=ceiling(length(images)/width),all_offsets_matched=TRUE)
}
jsonlite::write_json(checks,"offset-qualification.json",auto_unbox=TRUE,pretty=TRUE)
