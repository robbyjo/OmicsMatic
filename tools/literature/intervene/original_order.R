args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 6) stop("Original expression file, comma-separated set names, order, limit, showzero and new output required")
suppressPackageStartupMessages(library(UpSetR))
parts <- strsplit(tail(readLines(args[1], warn=FALSE), 1), ",", fixed=TRUE)[[1]]
pairs <- strsplit(parts, "=", fixed=TRUE)
if (any(lengths(pairs) != 2)) stop("Malformed original expression")
values <- as.numeric(vapply(pairs, "[", character(1), 2))
names(values) <- vapply(pairs, "[", character(1), 1)
input_names <- strsplit(args[2], ",", fixed=TRUE)[[1]]
data <- UpSetR::fromExpression(values)
bounds <- UpSetR:::FindStartEnd(data)
chosen <- UpSetR:::FindMostFreq(data, bounds[1], bounds[2], length(input_names))
remaining <- UpSetR:::Remove(data, bounds[1], bounds[2], chosen)
data <- UpSetR:::Wanted(data, remaining)
chosen <- UpSetR:::order_sets(data, chosen)
empty <- if (args[5] == "true") "on" else NULL
counter <- UpSetR:::Counter(data, length(chosen), bounds[1], chosen, as.numeric(args[4]),
                            "#ea5d4e", args[3], "degree", NULL, empty, c(TRUE,FALSE))
mask <- apply(counter[,input_names,drop=FALSE], 1, paste0, collapse="")
write.table(data.frame(mask=mask, count=counter$freq, x=counter$x), file=args[6], sep="\t", quote=FALSE, row.names=FALSE)
cat(paste(chosen,collapse=","), "\n")
