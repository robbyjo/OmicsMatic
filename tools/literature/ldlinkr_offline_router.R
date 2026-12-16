# Test-only router. The installed LDlinkR package and its argument, response and
# table-handling routines remain intact. Every httr HEAD/GET is confined to the
# caller's local fixture server. Preserve the actual HTTP method and query.
relay <- function() {
    args <- commandArgs(TRUE)
    stopifnot(identical(args[[1]], "--vanilla"))
    script <- args[[2]]
    payload <- args[-c(1, 2)]
    .libPaths(c(payload[[3]], .libPaths()))
    orig_head <- httr::HEAD
    orig_get <- httr::GET
    port <- Sys.getenv("LDLINKR_FIXTURE_PORT")
    stopifnot(grepl("^[0-9]{1,5}$", port))
    rewrite <- function(url) {
        allowed <- "^https://ldlink(?:\\.nci)?\\.nih\\.gov(/LDlinkRest/ld(?:hap|proxy)(?:\\?.*)?)$"
        if (!grepl(allowed, url, perl=TRUE)) stop("Unexpected URL in offline test")
        tail <- sub(allowed, "\\1", url, perl=TRUE)
        paste0("http://127.0.0.1:", port, tail)
    }
    testthat::local_mocked_bindings(
        HEAD = function(url, ...) orig_head(rewrite(url), httr::config(proxy=""), ...),
        GET = function(url, ...) orig_get(rewrite(url), httr::config(proxy=""), ...),
        .package = "httr", .env = environment())
    # The worker uses commandArgs(TRUE), so present exactly the normal Rscript
    # trailing arguments when running it from this test-only harness.
    e <- new.env(parent = globalenv())
    e$commandArgs <- function(trailingOnly = FALSE) {
        stopifnot(trailingOnly)
        payload
    }
    sys.source(script, envir=e)
}
relay()
