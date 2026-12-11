# SPDX-License-Identifier: GPL-3.0-or-later
# Compare the k10 reconstruction with original plotCells on exactly the same reconstructed labels.
suppressPackageStartupMessages(library(cytomapper))
suppressPackageStartupMessages(library(SingleCellExperiment))
args <- commandArgs(TRUE)
if (length(args)!=7L) stop("Use qualify_cytomapper_k10.R SOURCE_CELL_METADATA.rds ORIGINAL_MASKS.rds CLUSTERS.tsv JAVA FINAL.jar Rscript NEW_DIR")
metadata_path <- normalizePath(args[1]); mask_path <- normalizePath(args[2]); group_path <- normalizePath(args[3])
java <- normalizePath(args[4]); jar <- normalizePath(args[5]); rscript <- normalizePath(args[6]); dest <- args[7]
stopifnot(!dir.exists(dest),dir.create(dest,recursive=TRUE))
source <- readRDS(metadata_path)
labels <- utils::read.delim(group_path,colClasses=c(cell_id="character",cluster="integer"),check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(identical(names(labels),c("cell_id","cluster")),nrow(labels)==171085L,!anyDuplicated(labels$cell_id),
          !anyNA(labels$cluster),all(labels$cluster %in% 1:10))
ix <- match(labels$cell_id,colnames(source));stopifnot(!anyNA(ix),identical(colnames(source)[ix],labels$cell_id))
obj <- source[,ix]
obj$k10 <- factor(labels$cluster,levels=1:10)
path <- file.path(dest,"reconstructed-k10.rds")
saveRDS(obj,path)
ids <- c("P016_8","P007_9")
masks <- readRDS(mask_path)
mask <- masks[ids]
for (id in ids) stopifnot(identical(unique(as.character(obj$sample_id[obj$ID==id])),as.character(S4Vectors::mcols(mask[id])$sample_id)))
grDevices::pdf(NULL)
ref <- cytomapper::plotCells(mask,object=obj,cell_id="ObjectNumber",img_id="sample_id",colour_by="k10",return_images=TRUE)$images
grDevices::dev.off()
out <- file.path(dest,"packaged")
cmd <- c("-Xmx512m","-jar",jar,"cytomapper","plot-cells","--masks",mask_path,"--cells",path,
         "--cells-key","ID","--cell-key","ObjectNumber","--roi",paste(ids,collapse=","),"--phenotype-key","k10","--rscript",rscript,
         "--out",out,"--no-config","--no-log")
rc <- system2(java,shQuote(cmd),stdout=file.path(dest,"packaged.log"),stderr=file.path(dest,"packaged.stderr.log"))
if (rc!=0L) stop("Packaged rendering exited ",rc,". See the original and packaged logs.")
rec <- utils::read.delim(file.path(out,"runtime.tsv"),stringsAsFactors=FALSE)
stopifnot(identical(rec$roi,ids))
rgb_sha <- function(x) digest::digest(writeBin(as.double(as.array(x)),raw(),size=8,endian="little"),algo="sha256",serialize=FALSE)
cases <- lapply(seq_along(ids),function(i) {
    value <- readRDS(file.path(out,paste0(rec$image_prefix[i],".rds")))
    expected <- as.array(ref[[i]])
    stopifnot(identical(dim(value),dim(expected)),identical(as.double(value),as.double(expected)))
    list(roi=ids[i],cells=sum(obj$ID==ids[i]),width=dim(value)[1],height=dim(value)[2],rgb_values=length(value),sha256=rgb_sha(value))
})
hash <- function(path) digest::digest(file=path,algo="sha256")
receipt <- list(status="PASS",jar_sha256=hash(jar),source_cluster_sha256=hash(group_path),source_cell_metadata_sha256=hash(metadata_path),
                source_mask_sha256=hash(mask_path),reconstructed_rds_sha256=hash(path),source_cells=nrow(labels),cases=cases,
                scope="Original cytomapper and packaged rendering matched on the same reconstructed k10 labels. The author k10 object and historical cell assignments were unavailable.",
                selection="Stage III disease-free or relapsed and Location equals the explicit string Paracortex, following the documented reconstruction of the source's unbound symbol.")
jsonlite::write_json(receipt,file.path(dest,"comparison.json"),auto_unbox=TRUE,pretty=TRUE)
