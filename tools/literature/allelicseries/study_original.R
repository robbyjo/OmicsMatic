args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 3L && args[[1]] == "compare") {
  suppressPackageStartupMessages(library(AllelicSeries))
  direct <- normalizePath(args[[2]])
  files <- list.files(direct, pattern="^fit[.]rds$", full.names=TRUE, recursive=TRUE)
  stopifnot(length(files)>0L)
  for (f in files) {
    key <- substring(dirname(f), nchar(direct)+2L)
    packaged <- file.path(args[[3]], key, "original", "fit.rds")
    stopifnot(identical(readRDS(f), readRDS(packaged)))
  }
  cat(length(files), "complete original S4 objects match\n")
  quit(save="no", status=0)
}
if (length(args) != 2) stop("usage: study_original.R ROOT/inputs NEW_OUT, or compare DIRECT PACKAGED_ORIGINAL")
suppressPackageStartupMessages(library(AllelicSeries))
options(digits = 17)
input <- normalizePath(args[[1]])
output <- args[[2]]
if (file.exists(output)) stop("Output already exists")
dir.create(output, recursive = TRUE)
for (file in sort(list.files(input, pattern="^sumstats[.]tsv$", full.names=TRUE, recursive=TRUE))) {
  directory <- dirname(file)
  dst <- file.path(output, basename(dirname(directory)), basename(directory))
  dir.create(dst, recursive=TRUE)
  x <- read.delim(file, check.names=FALSE)
  mat <- read.delim(file.path(directory, "ld.tsv"), row.names=1, check.names=FALSE)
  stopifnot(identical(x$id, rownames(mat)), identical(x$id, colnames(mat)))
  warnings <- character()
  result <- tryCatch(withCallingHandlers(
    AllelicSeries::COASTSS(anno=x$anno, beta=x$beta, se=x$se, maf=x$maf, ld=as.matrix(mat)),
    warning=function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error=function(e) e)
  if (length(warnings)) writeLines(warnings, file.path(dst,"warnings.txt"))
  if (inherits(result,"error")) {
    writeLines(conditionMessage(result), file.path(dst,"error.txt"))
    next
  }
  saveRDS(result, file.path(dst,"fit.rds"))
  write.table(result@Pvals, file.path(dst,"pvalues.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
  write.table(result@Betas, file.path(dst,"betas.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
}
cat(as.character(packageVersion("AllelicSeries")), "\n")
