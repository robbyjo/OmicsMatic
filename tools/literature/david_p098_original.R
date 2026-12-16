# Read the saved text with the authentic offline S4 constructor.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !dir.exists(args[2L]),
          packageVersion("RDAVIDWebService") == "1.28.0")
dir.create(args[2L], recursive = TRUE)
options(digits = 17, OutDec = ".")
source_lines <- readLines(args[1L], warn = FALSE, encoding = "UTF-8")
local_copy <- tempfile(fileext = ".txt")
if (length(source_lines) && tail(source_lines, 1L) != "")
    source_lines <- c(source_lines, "")
writeLines(source_lines, local_copy, useBytes = TRUE)
obj <- RDAVIDWebService::DAVIDTermCluster(local_copy)
methods::validObject(obj)
blocks <- RDAVIDWebService::members(obj)
scores <- unname(RDAVIDWebService::enrichment(obj))
headers <- c("Category", "Term", "Count", "%", "PValue", "Genes", "List Total",
             "Pop Hits", "Pop Total", "Fold Enrichment", "Bonferroni", "Benjamini", "FDR")
sizes <- vapply(blocks, nrow, integer(1))
tab <- do.call(rbind, lapply(seq_along(blocks), function(i) {
    block <- as.data.frame(blocks[[i]])
    stopifnot(identical(names(block), make.names(headers)))
    names(block) <- headers
    data.frame(cluster_index = i, block, check.names = FALSE)
}))
save_table <- function(x, name) {
    write.table(x, file.path(args[2L], name), sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8")
}
save_table(data.frame(cluster_index = seq_along(scores), enrichment_score = scores,
                      terms = sizes), "clusters.tsv")
save_table(tab, "clustermembers.tsv")
unlink(local_copy)
