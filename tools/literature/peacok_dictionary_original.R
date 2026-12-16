args <- commandArgs(trailingOnly=TRUE)
if (length(args) == 2L) .libPaths(c(args[[2]], .libPaths()))
suppressPackageStartupMessages(library(PEACOK))
stopifnot(as.character(packageVersion("PEACOK")) == "1.0.7")
base <- args[[1]]; src <- file.path(base, "refs"); dest <- file.path(base, "stock")
dir.create(dest, showWarnings=FALSE)
res <- list()
for (f in sort(list.files(src, pattern="^datacode-.*[.]tsv$",full.names=TRUE))) {
  kind <- "unknown"; elapsed <- proc.time()[["elapsed"]]
  result <- tryCatch({
    if (PEACOK:::is.tree.code(f)) {
      kind <- "tree"
      x <- R.utils::withTimeout(PEACOK:::annotate.tree.code(f),timeout=160,onTimeout="error")
    } else {
      kind <- "flat"
      x <- data.table::fread(f,sep="\t",header=TRUE,data.table=TRUE,na.strings=c("", "NA"))
    }
    data.table::fwrite(x,file.path(dest,basename(f)),sep="\t",quote="auto",na="NA")
    list(ok=TRUE,rows=nrow(x),error="")
  },error=function(e) list(ok=FALSE,rows=NA_integer_,error=conditionMessage(e)))
  res[[length(res)+1L]] <- data.frame(file=basename(f),kind=kind,ok=result$ok,rows=result$rows,
                 seconds=unname(proc.time()[["elapsed"]]-elapsed),error=result$error)
  if (kind=="tree") message(basename(f)," ",result$ok)
}
data.table::fwrite(do.call(rbind,res),file.path(base,"stock-status.tsv"),sep="\t")
