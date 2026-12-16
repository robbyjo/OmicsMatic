# Independent use of the published Bioconductor API on files that already have DAVID's delimiters.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==4L)
if (nzchar(a[4L])) .libPaths(c(a[4L], .libPaths()))
stopifnot(as.character(packageVersion("RDAVIDWebService")) == "1.28.0")
emit <- function(x, name) write.table(x, file=file.path(a[3L], name), sep="\t",
                                      quote=FALSE, row.names=FALSE, na="NA")
options(digits=17, OutDec=".")
if (a[1L] == "chart") {
    d <- RDAVIDWebService::DAVIDFunctionalAnnotationChart(a[2L])
    emit(as(d, "data.frame"), "chart.tsv")
} else {
    d <- RDAVIDWebService::DAVIDTermCluster(a[2L])
    scores <- RDAVIDWebService::enrichment(d)
    members <- RDAVIDWebService::members(d)
    emit(data.frame(enrichment_score=unname(scores), terms=vapply(members, nrow, integer(1))), "clusters.tsv")
    tables <- lapply(seq_along(members), function(i) data.frame(cluster_index=i, as(members[[i]], "data.frame")))
    emit(do.call(rbind, tables), "clustermembers.tsv")
}
