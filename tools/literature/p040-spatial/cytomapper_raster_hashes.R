# SPDX-License-Identifier: GPL-3.0-or-later
# Compute a hash over every double in R array order, independent of RDS serialization.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
rows <- utils::read.delim(args[1], stringsAsFactors=FALSE, check.names=FALSE)
records <- lapply(seq_len(nrow(rows)), function(i) {
    array <- readRDS(rows$raster_path[i]); shape <- dim(array)
    stopifnot(length(shape)==3L,shape[3]==3L,shape[1]==rows$width[i],shape[2]==rows$height[i],all(is.finite(array)))
    digest <- digest::digest(writeBin(as.double(array),raw(),size=8,endian="little"),algo="sha256",serialize=FALSE)
    data.frame(panel=rows$panel[i],roi=rows$roi[i],width=shape[1],height=shape[2],rgb_values=prod(shape),sha256=digest)
})
utils::write.table(do.call(rbind,records),args[2],sep="\t",quote=FALSE,row.names=FALSE)
