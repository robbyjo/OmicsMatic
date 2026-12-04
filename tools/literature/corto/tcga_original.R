# Reference the original installed corto package for each tumor matrix, preserving order.
args <- commandArgs(TRUE)
if (length(args) != 5L) stop("Use VERSION LIB_ROOT MATRIX GMT OUTPUT")
version <- args[[1]]
root <- normalizePath(args[[2]])
.libPaths(c(file.path(root, paste0("lib-", version)), file.path(root, "r-deps"), .libPaths()))
suppressPackageStartupMessages(library(corto))
stopifnot(as.character(packageVersion("corto")) == version)
input <- read.delim(args[[3]], header=TRUE, row.names=1, check.names=FALSE, stringsAsFactors=FALSE)
matrix <- t(as.matrix(input))
storage.mode(matrix) <- "double"
stopifnot(nrow(matrix) == 20530L, ncol(matrix) == 79L)
fields <- strsplit(readLines(args[[4]]), "\t", fixed=TRUE)
sets <- setNames(lapply(fields, function(row) row[-c(1,2)]), vapply(fields, "[[", character(1), 1))
values <- corto::ssgsea(inmat=matrix, groups=sets, minsize=2)
stopifnot(identical(rownames(values), names(sets)), ncol(values) == ncol(matrix))
# The upstream call drops the sample dimnames during scaling. The authors'
# notebook restores them explicitly. The input sample order is authoritative.
colnames(values) <- colnames(matrix)
out <- as.data.frame(t(values))
stopifnot(identical(rownames(out), rownames(input)), !file.exists(args[[5]]))
out <- data.frame(sample_id=rownames(out), out, check.names=FALSE)
options(digits=17)
write.table(out, file=args[[5]], row.names=FALSE, quote=FALSE, sep="\t")
