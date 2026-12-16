args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L, as.character(packageVersion("GenABEL")) == "1.8.0")
table <- read.delim(args[1], check.names=FALSE, colClasses="character", na.strings=c("NA","NaN",""))
ids <- table[[1]]
results <- lapply(table[-1], function(v) {
    y <- GenABEL::rntransform(as.numeric(v))
    ifelse(is.na(y), "NA", sprintf("%.17g",y))
})
write.table(data.frame(id=ids,results,check.names=FALSE), file=args[2], sep="\t", quote=FALSE, row.names=FALSE)
