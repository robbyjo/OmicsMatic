# SPDX-License-Identifier: GPL-3.0-or-later
# Independent read-only compatibility check against the published database.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
compare <- function(original, rebuilt, receipt) {
    library(RSQLite)
    a <- DBI::dbConnect(SQLite(), original, flags = SQLITE_RO)
    on.exit(DBI::dbDisconnect(a))
    b <- DBI::dbConnect(SQLite(), rebuilt, flags = SQLITE_RO)
    on.exit(DBI::dbDisconnect(b), add = TRUE)
    stopifnot(identical(sort(DBI::dbListTables(a)), c("extra", "weights")),
              identical(sort(DBI::dbListTables(a)), sort(DBI::dbListTables(b))))
    counts <- c(extra = 1079L, weights = 215008L)
    for (table in names(counts)) {
        query <- paste("SELECT rowid AS source_order, * FROM", table, "ORDER BY rowid")
        expected <- DBI::dbGetQuery(a, query)
        actual <- DBI::dbGetQuery(b, query)
        stopifnot(nrow(actual) == counts[[table]],
                  identical(actual, expected, num.eq = FALSE, single.NA = FALSE))
        keys <- if (table == "extra") "gene" else c("gene", "varID")
        stopifnot(!anyNA(actual[keys]), !anyDuplicated(actual[keys]))
    }
    writeLines(c(paste0("r_version=", R.version.string),
                 paste0("rsqlite_version=", packageVersion("RSQLite")),
                 paste0("dbi_version=", packageVersion("DBI")),
                 paste0("rsqlite_engine=", RSQLite::rsqliteVersion()[["library"]])),
               receipt)
}
compare(args[[1L]], args[[2L]], args[[3L]])
