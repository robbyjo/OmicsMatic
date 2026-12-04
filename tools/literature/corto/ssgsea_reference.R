# Read the two original function definitions from an already checksum-verified CRAN archive.
args <- commandArgs(TRUE)
stopifnot(length(args) == 6L)
archive <- normalizePath(args[1])
source_env <- new.env(parent = baseenv())
source_env$qnorm <- stats::qnorm
source_env$relist <- utils::relist
for (file in c("corto/R/functions.R", "corto/R/gsea.R")) {
    stream <- pipe(paste("tar -xOzf", shQuote(archive), shQuote(file)))
    expressions <- parse(stream)
    close(stream)
    for (expr in expressions) {
        if (is.call(expr) && length(expr) >= 3L && identical(expr[[1]], as.name("<-")) &&
            is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% c("ssgsea", "arena"))
            eval(expr, source_env)
    }
}
stopifnot(is.function(source_env$ssgsea), is.function(source_env$arena))
# Construct original features-by-samples input, retaining duplicate feature names.
input <- read.delim(args[2], check.names=FALSE, colClasses="character", quote="", comment.char="",
                    na.strings=c("", "NA","NaN"))
expression <- matrix(as.numeric(as.matrix(input[-1])), nrow=nrow(input), ncol=ncol(input)-1L)
dimnames(expression) <- list(input[[1]], names(input)[-1])
members <- strsplit(readLines(args[3]), "\t", fixed=TRUE)
groups <- setNames(lapply(members, function(x) tail(x, -2)), vapply(members, "[[", "", 1L))
tryCatch({
    scores <- source_env$ssgsea(t(expression), groups, scale=as.logical(args[4]), minsize=as.integer(args[5]))
    cat("OK", if (is.null(colnames(scores))) "NULL" else "NAMED", "\n", sep="\t",
        file=paste0(args[6], ".status"))
    con <- file(args[6], "w")
    writeLines(paste(c("sample_id", rownames(scores)), collapse="\t"), con)
    for (i in seq_len(ncol(scores))) {
        label <- if (is.null(colnames(scores))) input[[1]][i] else colnames(scores)[i]
        writeLines(paste(c(label, sprintf("%.17g", scores[,i])), collapse="\t"), con)
    }
    close(con)
}, error=function(e) {
    writeLines(paste("ERROR", conditionMessage(e), sep="\t"), paste0(args[6], ".status"))
})
