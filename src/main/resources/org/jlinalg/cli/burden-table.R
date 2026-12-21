# SPDX-License-Identifier: GPL-3.0-or-later
# Check the Java pair table with a typed tibble and a lazy SQLite join.
args <- commandArgs(TRUE)
required <- c("tibble", "dplyr", "dbplyr", "gtools", "DBI", "RSQLite")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly=TRUE)]
if (length(missing)) {
    message("Install compatible versions of ", paste(missing, collapse=", "),
            " in the R library visible to Rscript --vanilla.")
    quit(status=3)
}
audit <- function() {
    x <- read.delim("audit-input.tsv", colClasses=c("integer","character","numeric","numeric"),
                    check.names=FALSE, quote="", na.strings=character(), comment.char="",
                    fileEncoding="UTF-8")
    x <- tibble::as_tibble(x, .name_repair="check_unique")
    stopifnot(!anyNA(x), identical(names(x), c("study", "gene", "z", "p")))
    pairs <- gtools::combinations(max(x$study), 2L)
    cutoff <- as.numeric(args[1])
    con <- DBI::dbConnect(RSQLite::SQLite(), ":memory:")
    on.exit(DBI::dbDisconnect(con), add=TRUE)
    a <- dplyr::copy_to(con, x, "burden", unique_indexes=list(c("gene","study")))
    b <- dplyr::rename(a, second=study, z2=z, p2=p)
    matched <- dplyr::inner_join(a, b, by="gene") |>
        dplyr::filter(study < second) |>
        dplyr::mutate(h1=p < !!cutoff, h2=p2 < !!cutoff,
                      same=(z > 0 & z2 > 0) | (z < 0 & z2 < 0)) |>
        dplyr::group_by(study, second) |>
        dplyr::summarise(SHARED=dplyr::n(), HIT1=sum(as.integer(h1), na.rm=TRUE),
                         HIT2=sum(as.integer(h2), na.rm=TRUE),
                         BOTH=sum(as.integer(h1 & h2), na.rm=TRUE),
                         CONCORDANT=sum(as.integer(h1 & h2 & same), na.rm=TRUE),
                         .groups="drop")
    writeLines(as.character(dbplyr::sql_render(matched)), "audit.sql")
    counts <- dplyr::collect(matched)
    # Preserve empty intersections and gtools enumeration order.
    index <- match(paste(pairs[,1],pairs[,2]), paste(counts$study, counts$second))
    stopifnot(sum(!is.na(index)) == nrow(counts))
    result <- data.frame(I=pairs[,1], J=pairs[,2])
    for (column in c("SHARED","HIT1","HIT2","BOTH","CONCORDANT")) {
        values <- counts[[column]][index]
        values[is.na(index)] <- 0L
        stopifnot(!anyNA(values))
        result[[column]] <- as.integer(values)
    }
    write.table(result, "audit-counts.tsv", row.names=FALSE, quote=FALSE, sep="\t")
    versions <- vapply(required, function(n) as.character(packageVersion(n)), character(1))
    writeLines(c(R.version.string, paste(required, versions)), "audit-versions.txt")
}
audit()
