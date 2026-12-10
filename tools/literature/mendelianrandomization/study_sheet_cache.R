# Preserve original workbook cells for historical R releases that lack readxl.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, !file.exists(args[2]))
expected <- "2870dc5668869ce6f42ea7a511e29ba8bd8c559b4273baa8795674e33231498f"
observed <- system2("sha256sum",shQuote(normalizePath(args[1])),stdout=TRUE)
stopifnot(startsWith(observed,paste0(expected," ")))
idx <- c(6,19:22)
sheets <- setNames(lapply(idx,function(i)
    as.data.frame(readxl::read_excel(args[1],sheet=i,col_names=FALSE,.name_repair="minimal"))),idx)
saveRDS(list(workbook_sha256=expected,sheets=sheets),args[2],version=2)
