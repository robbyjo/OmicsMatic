# Import saved DAVID enrichment results with the original Bioconductor client.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L)
op <- args[1L]
input <- args[2L]
out <- args[3L]
if (nzchar(args[4L])) .libPaths(c(args[4L], .libPaths()))
skip <- function(message) { cat(message, "\n", sep=""); quit(status=3L) }
if (!requireNamespace("RDAVIDWebService", quietly=TRUE))
    skip("Install RDAVIDWebService 1.28.0 and its dependencies, then supply --rscript or --r-library")
if (as.character(utils::packageVersion("RDAVIDWebService")) != "1.28.0")
    skip("Restore the qualified Bioconductor RDAVIDWebService 1.28.0 and retry")
if (op == "clusters" && (getRversion() < "4.0.0" || getRversion() >= "4.1.0"))
    skip("Use --rscript from the qualified R 4.0.x environment. The legacy cluster reader stops early on newer R type-conversion warnings")

headers <- c("Category","Term","Count","%","PValue","Genes","List Total","Pop Hits",
             "Pop Total","Fold Enrichment","Bonferroni","Benjamini","FDR")
header <- paste(headers, collapse="\t")
split_row <- function(text) strsplit(text, "\t", fixed=TRUE)[[1L]]
empty_chart <- function() {
    x <- as.data.frame(matrix(character(), nrow=0L, ncol=length(headers)), stringsAsFactors=FALSE)
    names(x) <- headers
    x
}
chart_table <- function(obj, expected) {
    methods::validObject(obj)
    if (nrow(obj) != expected) stop("Original reader returned a different number of term rows")
    if (!expected) return(empty_chart())
    if (!identical(names(obj), make.names(headers))) stop("Unexpected original result columns")
    x <- as.data.frame(lapply(as(obj, "data.frame"), function(v) if (is.factor(v)) as.character(v) else v),
                       check.names=FALSE, stringsAsFactors=FALSE)
    names(x) <- headers
    x
}
write_table <- function(x, name) utils::write.table(x, file=file.path(out, name), sep="\t",
             quote=FALSE, row.names=FALSE, col.names=TRUE, na="NA", fileEncoding="UTF-8")
read_report <- function() {
    lines <- readLines(input, warn=FALSE, encoding="UTF-8")
    options(digits=17, OutDec=".")
    if (op == "chart") {
        if (!length(lines) || lines[1L] != header)
            stop("Expected the 13-column DAVID functional annotation chart header")
        data <- lines[-1L]
        data <- data[nzchar(data)]
        if (any(lengths(strsplit(data, "\t", fixed=TRUE)) != length(headers)))
            stop("Malformed DAVID chart row. Supply all 13 tab-separated columns")
        obj <- RDAVIDWebService::DAVIDFunctionalAnnotationChart(input)
        table <- chart_table(obj, length(data))
        if (!nrow(table)) cat("WARNING. The original chart contains zero term rows. Check its export filters.\n")
        write_table(table, "chart.tsv")
    } else {
        # Validate shape independently: the original cluster reader can otherwise return a partial object.
        rank <- integer()
        sizes <- integer()
        i <- 1L
        while (i <= length(lines)) {
            if (!nzchar(lines[i])) { i <- i+1L; next }
            fields <- split_row(lines[i])
            if (length(fields) != 2L || !grepl("^Annotation Cluster [1-9][0-9]*$", fields[1L]) ||
                !grepl("^Enrichment Score: ", fields[2L])) stop("Expected Annotation Cluster N and Enrichment Score")
            number <- suppressWarnings(as.integer(sub("^Annotation Cluster ", "", fields[1L])))
            score <- suppressWarnings(as.numeric(sub("^Enrichment Score: ", "", fields[2L])))
            if (is.na(number) || !is.finite(score) || number %in% rank) stop("Invalid or repeated cluster number or score")
            rank <- c(rank, number)
            i <- i+1L
            if (i > length(lines) || lines[i] != header) stop("Expected all 13 DAVID columns in each cluster")
            i <- i+1L
            begin <- i
            while (i <= length(lines) && nzchar(lines[i])) {
                if (length(split_row(lines[i])) != length(headers)) stop("Malformed cluster term row or missing blank separator")
                i <- i+1L
            }
            if (begin == i) stop("DAVID cluster contains no member rows")
            sizes <- c(sizes, i-begin)
        }
        use <- input
        if (length(lines) && nzchar(tail(lines, 1L))) {
            use <- tempfile("david-export-", tmpdir=out)
            on.exit(unlink(use), add=TRUE)
            writeLines(c(lines, ""), useBytes=TRUE, con=use)
            cat("WARNING. Appended the blank final cluster separator required by the original reader to a temporary copy.\n")
        }
        obj <- RDAVIDWebService::DAVIDTermCluster(use)
        methods::validObject(obj)
        members <- RDAVIDWebService::members(obj)
        scores <- unname(RDAVIDWebService::enrichment(obj))
        if (length(members) != length(rank) || length(scores) != length(rank))
            stop("Original reader returned a partial cluster report. Use compatible R 4.0.x and check separators")
        ix <- order(rank)
        rank <- rank[ix]
        sizes <- sizes[ix]
        rows <- lapply(seq_along(rank), function(j) {
            x <- chart_table(members[[j]], sizes[j])
            data.frame(cluster_index=rank[j], x, check.names=FALSE, stringsAsFactors=FALSE)
        })
        flat <- if (length(rows)) do.call(rbind, rows) else data.frame(cluster_index=integer(), empty_chart(), check.names=FALSE)
        write_table(data.frame(cluster_index=rank, enrichment_score=scores, terms=sizes), "clusters.tsv")
        write_table(flat, "clustermembers.tsv")
        if (!length(rank)) cat("WARNING. The supplied report contains no clusters. Check the saved report and clustering settings.\n")
    }
    write_table(data.frame(R=as.character(getRversion()), RDAVIDWebService="1.28.0",
                           constructor=class(obj)[1L], input_report_lines=length(lines)), "runtime.tsv")
}
tryCatch(withCallingHandlers(read_report(), warning=function(w) {
    cat("WARNING. Original R reader: ", conditionMessage(w), "\n", sep="")
    invokeRestart("muffleWarning")
}), error=function(e) {cat(conditionMessage(e), "\n", sep=""); quit(status=2L)})
