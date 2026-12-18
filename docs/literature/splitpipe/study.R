# Read a doubly decompressed GSE233208 integrated RDS on stdin.
# Arguments are the case CSV.gz and an aggregate output path.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, !file.exists(args[2]))
cases <- read.csv(args[1], fileEncoding="UTF-8-BOM")
stopifnot(all(c("SampleID","Region") %in% names(cases)), nrow(cases)==96, !anyNA(cases$SampleID))
con <- file("stdin","rb")
y <- readRDS(con)
close(con)
m <- attr(y,"meta.data")
x <- attr(attr(y,"assays")[["RNA"]],"counts")
stopifnot(inherits(x,"dgCMatrix"), identical(rownames(m),colnames(x)),
          !anyDuplicated(rownames(m)), !anyDuplicated(cases$SampleID),
          setequal(m$SampleID,cases$SampleID), !anyNA(m$Batch), !anyNA(m$cell_barcode),
          !anyNA(m$nCount_RNA), !anyNA(m$pct_counts_mt), !anyNA(m$doublet_scores))
depth <- Matrix::colSums(x)
detected <- diff(x@p)
positive <- 0
for (lo in seq(1,length(x@x),by=1000000)) {
  v <- x@x[lo:min(length(x@x),lo+999999)]
  stopifnot(all(is.finite(v)), all(v>=0))
  positive <- positive+sum(v>0)
}
per.batch <- table(m$Batch)
v <- c(cells=nrow(m), genes=nrow(x), samples=length(unique(m$SampleID)),
       case_rows=nrow(cases), exact_sample_matches=length(intersect(as.character(m$SampleID),as.character(cases$SampleID))), stored_entries=length(x@x), positive_entries=positive,
       distinct_barcodes=length(unique(m$cell_barcode)),
       distinct_batch_barcodes=nrow(unique(m[c("Batch","cell_barcode")])),
       distinct_batch_sublibrary_barcodes=nrow(unique(m[c("Batch","Sublibrary","cell_barcode")])),
       depth_min=min(depth),depth_max=max(depth),depth_sum=sum(depth),
       depth_mismatches=sum(depth!=m$nCount_RNA),
       stored_feature_mismatches=sum(detected!=m$nFeature_RNA),
       region_mismatches=sum(as.character(m$Region)!=as.character(cases$Region[match(m$SampleID,cases$SampleID)])),
       outside_global=sum(depth<250 | depth>50000 | m$pct_counts_mt>10),
       outside_batch5=sum(m$Batch=="Batch5" & (depth<500 | m$pct_counts_mt>5)),
       setNames(as.numeric(per.batch),names(per.batch)),
       setNames(as.numeric(table(m$Region)),names(table(m$Region))))
stopifnot(!anyNA(v))
options(scipen=999,digits=16)
print(v)
write.table(data.frame(metric=names(v),value=as.numeric(v)),file=args[2],quote=FALSE,
            sep="\t",row.names=FALSE)
