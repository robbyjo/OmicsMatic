# SPDX-License-Identifier: GPL-3.0-or-later
# Expression-only reconstruction of P087 Fig. 7a/b from pinned GEO inputs.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3, as.character(packageVersion("limma"))=="3.68.5")
series <- gzfile(args[1], "rt")
repeat {
    line <- readLines(series, n=1, warn=FALSE)
    stopifnot(length(line)==1)
    if (startsWith(line, "!series_matrix_table_begin")) break
    if (!nzchar(line)) next
    fields <- strsplit(line, "\t", fixed=TRUE)[[1]]
    values <- gsub('^"|"$', '', fields[-1])
    if (fields[1]=="!Sample_title") title <- values
    if (fields[1]=="!Sample_description") description <- values
    if (fields[1]=="!Sample_characteristics_ch1" &&
        startsWith(values[1], "activation stimuli: ")) stimulus <- sub("^activation stimuli: ", "", values)
}
mat <- read.delim(series, row.names=1, nrows=47463, check.names=FALSE,
                  colClasses=c("character",rep("numeric",384)))
stopifnot(readLines(series,n=1) == "!series_matrix_table_end")
close(series)
stopifnot(all(dim(mat)==c(47463,384)), length(stimulus)==384, length(description)==384,
          length(title)==384, all(is.finite(as.matrix(mat))))
annotation <- gzfile(args[2], "rt")
repeat {
    line <- readLines(annotation,n=1,warn=FALSE)
    stopifnot(length(line)==1)
    if (startsWith(line, "!platform_table_begin")) break
}
platform <- read.delim(annotation, quote="", fill=TRUE, check.names=FALSE, colClasses="character",
                       na.strings=character())
close(annotation)
stopifnot(!anyDuplicated(platform$ID))
gene <- platform[["Gene symbol"]][match(rownames(mat), platform$ID)]
mat <- limma::normalizeBetweenArrays(as.matrix(mat))
keep <- description %in% c("Monocyte","Macrophage")
title <- gsub(" ", "", sub("\\[.*\\]", "", title))
idx <- title=="Monocyte_CD14+"
title[idx] <- paste(title[idx],stimulus[idx])
stopifnot(sum(keep)==314, length(unique(title[keep]))==67)
# Maximize each array over all probes for a symbol before pooling replicate arrays.
rows <- split(seq_len(nrow(mat)), gene)
rows <- rows[nzchar(names(rows))]
print(c(symbols=length(rows), missing=sum(is.na(gene)), blank=sum(gene=="",na.rm=TRUE)))
stopifnot(length(rows)==19262)
mat <- mat[,keep]
maxima <- vapply(rows, function(ids) {
    a <- mat[ids[1],]
    for (i in ids[-1]) a <- pmax(a,mat[i,])
    unname(a)
}, numeric(ncol(mat)))
conditions <- split(seq_len(nrow(maxima)),title[keep])
expr <- t(vapply(conditions, function(ids) {
    part <- maxima[ids,,drop=FALSE]
    if (length(ids)==2L) return(colMeans(part))
    if (length(ids)==3L) return(pmax(pmin(part[1,],part[2,]),pmin(pmax(part[1,],part[2,]),part[3,])))
    apply(part,2,median)
}, numeric(ncol(maxima))))
colnames(expr) <- names(rows)
stopifnot(all(dim(expr)==c(67,19262)), all(is.finite(expr)), !anyDuplicated(colnames(expr)))
# The authors wrote and reloaded a CSV before computing the correlations.
path <- file.path(args[3],"expression.csv")
write.csv(t(expr),path)
expr <- t(as.matrix(read.csv(path,row.names=1,check.names=FALSE)))
targets <- c("OLR1","GPNMB")
stopifnot(all(targets %in% colnames(expr)))
rho <- cor(expr, expr[,targets])
out <- gzfile(file.path(args[3],"expression.tsv.gz"),"wt")
writeLines(paste(c("sample_id",colnames(expr)),collapse="\t"),out)
for (i in seq_len(nrow(expr))) writeLines(paste(c(rownames(expr)[i], sprintf("%.17g",expr[i,])),collapse="\t"),out)
close(out)
write.table(data.frame(gene=rownames(rho),OLR1=sprintf("%.17g",rho[,1]),GPNMB=sprintf("%.17g",rho[,2])),
            file.path(args[3],"reference.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
