# Original R implementation from Maier et al. is installed separately.
options(warn = 1, stringsAsFactors = FALSE)
if (!requireNamespace("jsonlite", quietly = TRUE)) {
    message("Install jsonlite in the selected R library so the ADMIXTOOLS 2 worker can read its request.")
    quit(status = 3L)
}
job <- jsonlite::fromJSON(commandArgs(TRUE)[1], simplifyVector = FALSE)
o <- job$options
warns <- character()
note <- function(text) warns <<- unique(c(warns, text))
fail <- function(text) stop(text, call. = FALSE)
skip <- function(text) {
    writeLines(text, file.path(job$stage, "runtime-error.txt"))
    message(text)
    quit(status = 3L)
}
bool <- function(x) {
    if (tolower(x) %in% c("true", "yes", "1")) TRUE
    else if (tolower(x) %in% c("false", "no", "0")) FALSE
    else fail(paste("Expected a boolean, received", x))
}
int <- function(x) as.integer(x)
num <- function(x) as.numeric(x)
boot <- function(x) if (tolower(x) %in% c("true", "false")) bool(x) else int(x)
lsq <- function(x) if (identical(x, "2")) 2 else bool(x)
opt <- function(x, fallback = NULL) if (is.null(o[[x]])) fallback else o[[x]]
set_options <- function(args, bools = character(), ints = character(), nums = character(), strs = character()) {
    for (k in c(bools, ints, nums, strs)) {
        if (is.null(o[[k]])) next
        val <- o[[k]]
        args[[chartr("-", "_", k)]] <- if (k %in% bools) bool(val) else if (k %in% ints) int(val) else if (k %in% nums) num(val) else val
    }
    args
}
ids <- function(path) {
    if (is.null(path)) return(NULL)
    vals <- trimws(readLines(path, warn = FALSE, encoding = "UTF-8"))
    vals <- vals[nzchar(vals) & !startsWith(vals, "#")]
    if (!length(vals) || anyDuplicated(vals) || any(grepl("[\t\r\n]", vals))) fail(paste("Supply distinct population identifiers, one per line, in", basename(path)))
    vals
}
table_out <- function(name, tab) {
    if (is.null(tab)) return(invisible(NULL))
    tab <- as.data.frame(tab, optional = TRUE)
    if (anyDuplicated(names(tab))) fail(paste("Duplicated source column in", name))
    # Keep round-trip precision, unavailable values and source labels distinct.
    for (key in names(tab)) {
        x <- tab[[key]]
        if (is.list(x)) {
            tab[[key]] <- vapply(x, function(val) as.character(jsonlite::toJSON(val, auto_unbox = TRUE, digits = NA, na = "string")), character(1))
        } else if (is.double(x)) {
            tab[[key]] <- sprintf("%.17g", x)
            tab[[key]][is.na(x) & !is.nan(x)] <- NA_character_
        }
    }
    write.table(tab, file.path(job$products, paste0(name, ".tsv")), sep = "\t", row.names = FALSE,
                quote = FALSE, na = "NA", fileEncoding = "UTF-8")
}
save_result <- function(x, name = "result.rds") saveRDS(x, file.path(job$products, name))
fields <- function(x, keys, context, nonempty = TRUE) {
    if (!is.data.frame(x) || !all(keys %in% names(x)) || (nonempty && !nrow(x))) fail(paste("Incomplete original", context))
}
get_blocks <- function(data, pops = NULL) {
    x <- getFromNamespace("get_f2", "admixtools")(data, pops = pops)
    validate_blocks(x)
    x
}
validate_blocks <- function(x) {
    dims <- dim(x)
    labs <- dimnames(x)
    if (!is.numeric(x) || length(dims) != 3L || any(dims == 0L) || is.null(labs[[1]]) ||
        is.null(labs[[2]]) || !identical(labs[[1]], labs[[2]]) || anyNA(labs[[1]]) || anyDuplicated(labs[[1]]) ||
        any(!nzchar(labs[[1]])) || !any(is.finite(x))) fail("Expected a reportable square population-by-population array of original SNP blocks with matching ordered labels")
    if (is.null(labs[[3]]) || !all(is.finite(suppressWarnings(as.numeric(sub("^l", "", labs[[3]])))))) fail("Expected original block-length labels on the third array dimension, as supplied by f2_from_geno")
}
read_graph <- function(path) {
    if (grepl("\\.rds$", path, ignore.case = TRUE)) {
        graph <- readRDS(path)
        if (!inherits(graph, "igraph") && !is.matrix(graph) && !is.data.frame(graph)) fail("Expected an original igraph or from/to edge table in graph RDS")
    } else if (grepl("\\.tsv(?:\\.gz)?$", path, ignore.case = TRUE, perl = TRUE)) {
        graph <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character", quote = "", comment.char = "", na.strings = character())
        if (!identical(names(graph)[1:2], c("from", "to"))) fail("Graph TSV requires first columns from and to")
        for (k in intersect(c("lower", "upper"), names(graph))) {
            old <- graph[[k]]
            graph[[k]] <- suppressWarnings(as.numeric(old))
            if (any(is.na(graph[[k]]) & !(old %in% c("", "NA")))) fail(paste("Invalid edge bound", k))
        }
    } else graph <- admixtools::parse_qpgraph_graphfile(path)
    graph
}
topology <- function(graph) {
    if (inherits(graph, "igraph")) graph
    else igraph::graph_from_edgelist(as.matrix(graph[, 1:2, drop = FALSE]), directed = TRUE)
}
summarize_original <- function() {
    for (pkg in c("admixtools", "digest", "igraph"))
        if (!requireNamespace(pkg, quietly = TRUE)) skip(paste("R package", pkg, "or a linked dependency is unavailable. Use the documented ADMIXTOOLS 2 Rscript deployment."))
    lock <- jsonlite::fromJSON(file.path(job$client, "release.json"), simplifyVector = FALSE)
    desc <- utils::packageDescription("admixtools")
    if (!identical(as.character(utils::packageVersion("admixtools")), lock$version) ||
        (!is.null(desc$RemoteSha) && !identical(desc$RemoteSha, lock$commit)))
        skip("Restore ADMIXTOOLS 2 v2.0.1, packageVersion 2.0.0, from the pinned source commit.")
    for (key in names(lock$functions)) {
        f <- tryCatch(getFromNamespace(key, "admixtools"), error = function(e) NULL)
        if (!is.function(f)) skip(paste("Missing pinned ADMIXTOOLS 2 function", key))
        txt <- paste(c(deparse(args(f), width.cutoff = 500L), deparse(body(f), width.cutoff = 500L)), collapse = "\n")
        if (!identical(digest::digest(txt, algo = "sha256", serialize = FALSE), lock$functions[[key]]))
            skip(paste("Incompatible ADMIXTOOLS 2 source fingerprint for", key, "in the selected R deployment. Restore the pinned release."))
    }
    source(file.path(job$client, "models.R"), local = TRUE)
    data <- if (!is.null(o[["f2-rds"]])) {
        x <- readRDS(o[["f2-rds"]]); validate_blocks(x); x
    } else if (!is.null(o[["f2-dir"]])) o[["f2-dir"]] else o[["geno-prefix"]]
    if (!is.null(o$seed)) set.seed(int(o$seed))
    result <- switch(job$operation,
        "f2-original" = run_f2(data),
        "qpadm-original" = run_rank(data, TRUE),
        "qpwave-original" = run_rank(data, FALSE),
        "qpgraph-original" = run_graph(data),
        "find-graphs-original" = run_search(data),
        "compare-graphs-original" = run_compare(data),
        fail("Unknown original ADMIXTOOLS 2 operation"))
    files <- list.files(job$products, full.names = TRUE)
    products <- setNames(lapply(files, function(file) list(bytes = file.size(file), sha256 = digest::digest(file = file, algo = "sha256"))), basename(files))
    report <- c(list(operation = job$operation, package_version = lock$version, source_tag = lock$tag,
                     source_commit = lock$commit, function_fingerprints_verified = length(lock$functions),
                     R_version = R.version.string, libraries = lapply(c("admixtools", "igraph", "furrr", "dplyr"), function(p) paste(p,utils::packageVersion(p)))),
                result, list(products = products, warnings = as.list(warns)))
    jsonlite::write_json(report, file.path(job$stage, "original-result.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
tryCatch(withCallingHandlers(summarize_original(), warning = function(w) note(conditionMessage(w))), error = function(e) {
    msg <- conditionMessage(e)
    writeLines(msg, file.path(job$stage, "runtime-error.txt")); message(msg)
    quit(status = 2L)
})
