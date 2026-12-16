# SPDX-License-Identifier: GPL-3.0-or-later
# R and the package can include the full request URL in error messages.
# The Java caller discards both process output streams. Emit only fixed exit
# codes on failure and verified scientific tables on success.
main <- function(args) {
    mode <- args[[1L]]
    version <- args[[2L]]
    library <- args[[3L]]
    populations <- strsplit(args[[4L]], ",", fixed = TRUE)[[1L]]
    build <- args[[5L]]
    measure <- args[[6L]]
    window <- as.integer(args[[7L]])
    variants <- args[-seq_len(7L)]
    token <- Sys.getenv("LDLINK_TOKEN", unset = "")
    if (!nzchar(token) || !grepl("^[A-Za-z0-9._~-]+$", token)) return(31L)
    if (nzchar(library)) .libPaths(c(library, .libPaths()))
    if (!requireNamespace("LDlinkR", quietly = TRUE) || !requireNamespace("httr", quietly = TRUE)) return(32L)
    if (as.character(utils::packageVersion("LDlinkR")) != version) return(32L)

    # Keep the token on the fixed NIH endpoint chosen by the package.
    httr::set_config(httr::config(followlocation = FALSE))
    on.exit(httr::reset_config(), add = TRUE)
    opts <- list(pop = populations, token = token, file = FALSE)
    if (version != "1.1.2") opts$genome_build <- build
    if (mode == "proxy") {
        opts$snp <- variants[[1L]]
        opts$r2d <- measure
        if (version == "1.4.0") opts$win_size <- window
        method <- LDlinkR::LDproxy
    } else {
        opts$snps <- variants
        method <- LDlinkR::LDhap
    }
    value <- tryCatch(suppressWarnings(suppressMessages(do.call(method, opts))),
                      error = function(e) {
                          if (inherits(e, c("http_401","http_403","http_429","http_5xx","curl_error"))) return(NULL)
                          structure(list(), class = "invalid_ldlinkr_result")
                      })
    if (is.null(value)) return(33L)
    expected <- if (mode == "proxy") c("RS_Number","R2","Dprime") else c("Count","Frequency")
    if (!is.data.frame(value) || nrow(value) == 0L || !all(expected %in% names(value))) return(2L)
    # Never publish a service error that echoes the token inside a table.
    if (any(grepl(token, names(value), fixed = TRUE)) ||
        any(vapply(value, function(column) any(grepl(token, as.character(column), fixed = TRUE)), logical(1)))) return(2L)
    utils::write.table(value, "result.tsv", sep = "\t", row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    metadata <- data.frame(R = as.character(getRversion()), LDlinkR = version,
                           httr = as.character(utils::packageVersion("httr")), rows = nrow(value))
    utils::write.table(metadata, "runtime.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
    0L
}
status <- tryCatch(main(commandArgs(trailingOnly = TRUE)), error = function(e) 2L)
quit(save = "no", status = status)
