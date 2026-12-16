# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
op <- args[[1L]]
if (nzchar(args[[2L]])) .libPaths(c(args[[2L]], .libPaths()))
skip <- function(message) { cat("SKIP3. ", message, "\n", sep = ""); quit(status = 3L) }
if (!requireNamespace("OncoScore", quietly = TRUE))
    skip("Install OncoScore 1.30.0 and biomaRt, then provide the correct --r-library.")
if (as.character(utils::packageVersion("OncoScore")) != "1.30.0")
    skip("Install Bioconductor OncoScore 1.30.0 in a separate --r-library and retry.")
options(digits = 17, scipen = 999)
read_input <- function(path) if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
write_matrix <- function(x, stem) {
    saveRDS(x, paste0(stem, ".rds"))
    restored <- readRDS(paste0(stem, ".rds"))
    stopifnot(is.matrix(x), identical(x, restored))
    result <- data.frame(gene = as.character(rownames(x)), x, check.names = FALSE)
    utils::write.table(result, paste0(stem, ".tsv"), quote = FALSE, row.names = FALSE, sep = "\t", na = "NA")
}
utc <- function() format(Sys.time(), "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")
run <- function() {
    start <- utc()
    con <- read_input(args[[3L]])
    on.exit(close(con))
    if (op == "score-original") {
        d <- utils::read.delim(con, check.names = FALSE, quote = "", comment.char = "",
                               na.strings = character(), colClasses = "character")
        counts <- matrix(as.numeric(unlist(d[2:3], use.names = FALSE)), nrow = nrow(d),
                         dimnames = list(d[[1L]], names(d)[2:3]))
        mode <- switch(args[[4L]], "2" = "Log2", "e" = "Log", "5" = "Log5", "10" = "Log10")
        numeric_option <- function(s) if (s == "NA") NA_real_ else as.numeric(s)
        result <- OncoScore::compute.oncoscore(counts, filter.threshold = numeric_option(args[[5L]]),
                            analysis.mode = mode, cutoff.threshold = numeric_option(args[[6L]]),
                            filter.invalid = as.logical(args[[7L]]))
        write_matrix(result, "scores")
    } else {
        ids <- unique(readLines(con, warn = FALSE))
        fields <- if (args[[4L]] == "custom") args[[5L]] else NA_character_
        pieces <- vector("list", length(ids))
        for (i in seq_along(ids)) {
            if (i > 1L) Sys.sleep(1.5)
            pieces[[i]] <- OncoScore::perform.query(ids[i], custom.search = fields)
        }
        result <- do.call(rbind, pieces)
        if (all(is.na(result))) skip("The original package could not retrieve any PubMed counts. Check network access or use a saved count table.")
        write_matrix(result, "counts")
    }
    utils::write.table(data.frame(edition = "1.30.0", r = R.version.string,
                     biomaRt = as.character(utils::packageVersion("biomaRt")), operation = op,
                     started_utc = start, ended_utc = utc()), "runtime.tsv",
                     quote = FALSE, row.names = FALSE, sep = "\t")
}
tryCatch(withCallingHandlers(run(), warning = function(w) {
    cat("WARNING. ", trimws(gsub("[\r\n]+", " ", conditionMessage(w))), "\n", sep = "")
    invokeRestart("muffleWarning")
}), error = function(e) {
    msg <- conditionMessage(e)
    if (grepl("number of references|parsing XML", msg, ignore.case = TRUE))
        msg <- paste(msg, "The original requires complete PubMed ID lists. Try oncoscore query for count-only snapshots.")
    if (grepl("subscript out of bounds", msg))
        msg <- paste(msg, "With missing totals, use --filter-invalid true or --minimum-citations NA.")
    cat("FAIL2. ", msg, "\n", sep = "")
    quit(status = 2L)
})
