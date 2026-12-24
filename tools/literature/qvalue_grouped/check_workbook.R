# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla check_workbook.R AIDA_FIGURE3_XLSX COMPARISON_FOLDER
# Use the comparison directory produced by verify.py. Leave the original workbook unchanged.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Expected the source workbook and the verify.py output directory")
if (!requireNamespace("readxl", quietly=TRUE)) {
    message("SKIP3. Install readxl where permitted or skip this independent workbook check.")
    quit(status=3L)
}
labels <- c("BP_pval","DICE_pval","GTExWB_pval","GTExLCL_pval","ImmuNexUT_pval")
inferred <- as.data.frame(readxl::read_excel(args[1], skip=2))
typed <- as.data.frame(readxl::read_excel(args[1], skip=2,
    col_types=c(rep("guess",14),rep("numeric",5),"guess")))
stopifnot(identical(names(typed)[15:19], labels), nrow(typed)==11577L,
          all(vapply(typed[labels],is.numeric,logical(1))))
out <- file.path(args[2],"workbook")
if (file.exists(out)) stop("Supply a new comparison directory")
read <- function(file) read.delim(file.path(args[2],"AIDA",file),check.names=FALSE,
                                   colClasses="character",quote="",comment.char="")
tests <- read("tests.tsv")
expected <- read("reference.tsv")
idx <- as.integer(tests$id)-3L
at <- cbind(idx,match(tests$source,labels))
values <- function(df) as.matrix(df[labels])[at]
x <- values(typed)
y <- values(inferred)
p <- as.numeric(tests$p)
stopifnot(length(x)==22768L, all(typed[["Cell type"]][idx]==tests$cell),
          all(tests$selection=="all_conditional" | typed[["sSNP rank"]][idx]==0),
          sum(is.finite(as.matrix(typed[labels])))==sum(tests$selection=="all_conditional"),
          sum(is.finite(as.matrix(typed[typed[["sSNP rank"]]==0,labels])))==sum(tests$selection=="lead_only"),
          all(is.finite(x)), all(is.finite(p)), all(abs(x-p)<=1e-14*p),
          identical(tests$p,expected$p))
audit <- do.call(rbind,lapply(labels,function(label) {
    column <- typed[[label]]
    legacy <- as.numeric(inferred[[label]])
    stopifnot(identical(is.na(column),is.na(legacy)))
    data.frame(column=label, first_data_row=min(which(!is.na(column))), observed=sum(!is.na(column)),
               inferred=typeof(inferred[[label]]), explicit=typeof(column),
               changed=sum(column!=legacy,na.rm=TRUE), version=as.character(packageVersion("readxl")))
}))
if (!dir.create(out)) stop("Could not create workbook check folder")
write.table(audit,file.path(out,"columns.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
for (k in c("explicit","inferred")) {
    z <- if (k=="explicit") x else y
    write.table(data.frame(family=expected$family,p=sprintf("%.17g",z)),
                file.path(out,paste0(k,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
print(audit)
