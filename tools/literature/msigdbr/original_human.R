# Compare the native human membership command with the original archived R package.
# Usage: LC_COLLATE=C Rscript --vanilla original_human.R NEW_DIRECTORY [case ...]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply a new output directory and optional case names.")
root <- args[1L]
if (file.exists(root) || !dir.create(root, recursive = FALSE, mode = "0700")) {
    stop("Supply a new directory below an existing parent.")
}
stopifnot(as.character(utils::packageVersion("msigdbr")) == "7.5.1")
Sys.setlocale("LC_COLLATE", "C")
cases <- list(
    all = list(), H = list(category = "H"), C8 = list(category = "C8"),
    C2 = list(category = "C2"), C5 = list(category = "C5"),
    full_bp = list(category = "C5", subcategory = "GO:BP"),
    short_bp = list(category = "C5", subcategory = "BP"),
    across_bp = list(subcategory = "BP"),
    bad_category = list(category = "h"), bad_subcategory = list(category = "H", subcategory = "BP")
)
selected <- if (length(args) > 1L) args[-1L] else names(cases)
if (!all(selected %in% names(cases)) || anyDuplicated(selected)) stop("Unknown or repeated benchmark case.")

# Keep the upstream row order. Distinguish an R NA from an empty string or literal \N.
escape <- function(x) {
    vals <- unique(x)
    encoded <- as.character(vals)
    for (pair in list(c("\\", "\\\\"), c("\t", "\\t"), c("\r", "\\r"), c("\n", "\\n"))) {
        encoded <- gsub(pair[1L], pair[2L], encoded, fixed = TRUE)
    }
    encoded[is.na(vals)] <- "\\N"
    encoded[match(x, vals)]
}
stopifnot(identical(escape(c("", NA_character_, "\\N", "\t\r\n")), c("", "\\N", "\\\\N", "\\t\\r\\n")))

write_table <- function(x, path) {
    stream <- gzfile(path, open = "wb", compression = 1)
    on.exit(close(stream))
    writeLines(paste(names(x), collapse = "\t"), stream, useBytes = TRUE)
    for (start in seq.int(1L, nrow(x), by = 25000L)) {
        ix <- seq.int(start, min(start + 24999L, nrow(x)))
        columns <- lapply(x, function(v) escape(v[ix]))
        writeLines(do.call(paste, c(unname(columns), list(sep = "\t"))), stream, useBytes = TRUE)
    }
}
for (case in selected) {
    cat(format(Sys.time(), tz = "UTC"), case, "\n")
    arguments <- c(list(species = "Homo sapiens"), cases[[case]])
    if (startsWith(case, "bad_")) {
        message <- tryCatch({ do.call(msigdbr::msigdbr, arguments); NA_character_ },
                            error = function(e) conditionMessage(e))
        expected <- if (case == "bad_category") "unknown category" else "unknown subcategory"
        stopifnot(identical(message, expected))
        writeLines(message, file.path(root, paste0(case, ".error")))
    } else {
        result <- do.call(msigdbr::msigdbr, arguments)
        stopifnot(is.data.frame(result), ncol(result) == 15L, nrow(result) > 0L)
        write_table(result, file.path(root, paste0(case, ".tsv.gz")))
        cat("  memberships", nrow(result), "gene sets", length(unique(result$gs_id)), "\n")
        rm(result)
        invisible(gc())
    }
}
writeLines(capture.output(sessionInfo()), file.path(root, "R-session.txt"))
