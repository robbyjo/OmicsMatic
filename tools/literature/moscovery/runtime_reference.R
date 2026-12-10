# Independent source oracle. Extract assignments from knitr's original R script and evaluate them verbatim.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("usage: Rscript runtime_reference.R NOTEBOOK SCORES OUTPUT_DIRECTORY")
dest <- args[3]
extracted <- file.path(dest,"notebook.R")
invisible(knitr::purl(args[1],output=extracted,documentation=0,quiet=TRUE))
src <- parse(extracted,keep.source=FALSE)
env <- new.env(parent=globalenv())
env$loy_data <- read.delim(args[2],colClasses=c("character","numeric"))
kept <- 0L
for (e in src) {
  if (!is.call(e) || !identical(e[[1]],as.name("<-"))) next
  lhs <- e[[2]]
  if (identical(lhs,as.name("threshold")) || (is.call(lhs) && identical(lhs[[1]],as.name("$")) &&
      identical(lhs[[2]],as.name("loy_data")))) {
    eval(e,envir=env)
    kept <- kept+1L
  }
}
if (kept!=6L) stop("Unexpected number of source computational assignments")
options(digits=17)
write.table(env$loy_data,file.path(dest,"literal.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(sprintf("%.17g",env$threshold),file.path(dest,"threshold.txt"))
