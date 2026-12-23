#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Invoke with verify.py, which pins the versions and checks all inputs first.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
source_dir <- args[[1L]]
dest <- args[[2L]]
options(digits = 17, warn = 1)
suppressPackageStartupMessages(library(ggplot2))
stopifnot(packageVersion("stringr") == "1.6.0")
# Resolve the four unmodified release functions without requiring an installed
# Bioconductor stack. Only the slots used by these functions are populated.
take <- function(file, symbol) {
    code <- parse(file.path(source_dir, file), encoding = "UTF-8")
    chosen <- Filter(function(s) is.call(s) && identical(s[[1L]], as.name("<-")) &&
                        identical(s[[2L]], as.name(symbol)), as.list(code))
    stopifnot(length(chosen) == 1L)
    eval(chosen[[1L]], envir = globalenv())
}
take("gsea.R", "gseaScores")
take("theme.R", "theme_dose")
take("gseaplot.R", "gsInfo")
take("gseaplot.R", "gseaplot.gseaResult")
setClass("RankedExample", slots = c(geneList = "numeric", geneSets = "list", params = "list",
                                    gene2Symbol = "character", result = "data.frame"))
write_tsv <- function(path, x) {
    for (k in names(x)) if (is.double(x[[k]])) x[[k]] <- sprintf("%.17g", x[[k]])
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
}
make_case <- function(name, metric, members, id, power, reported = NULL) {
    path <- file.path(dest, name)
    stopifnot(dir.create(path))
    actual <- gseaScores(metric, members, power)$ES
    if (is.null(reported)) reported <- actual
    obj <- new("RankedExample", geneList = metric, geneSets = setNames(list(members), id),
               params = list(exponent = power), gene2Symbol = character(),
               result = data.frame(ID = id, Description = id, enrichmentScore = reported, row.names = id))
    info <- gsInfo(obj, id)
    # Build each original panel separately. This bypasses only the aplot layout.
    walk <- ggplot_build(gseaplot.gseaResult(obj, id, by = "runningScore", title = id))$data
    bars <- ggplot_build(gseaplot.gseaResult(obj, id, by = "preranked", title = id))$data
    hits <- which(info$position == 1L)
    marker <- walk[[3L]]$xintercept
    stopifnot(length(walk) == 4L, length(bars) == 1L, length(marker) == 1L,
              marker == which.min(abs(info$runningScore - reported)), walk[[4L]]$yintercept == 0,
              all(walk[[1L]]$ymin == info$ymin), all(walk[[1L]]$ymax == info$ymax),
              all(walk[[2L]]$x == info$x), all(walk[[2L]]$y == info$runningScore),
              nrow(bars[[1L]]) == length(hits), all(bars[[1L]]$x == hits),
              all(bars[[1L]]$y == metric[hits]), all(bars[[1L]]$yend == 0))
    write_tsv(file.path(path, "ranking.tsv"), data.frame(gene = names(metric), statistic = unname(metric)))
    write_tsv(file.path(path, "memberships.tsv"), data.frame(term = id, gene = members))
    write_tsv(file.path(path, "result.tsv"), obj@result)
    write_tsv(file.path(path, "reference.tsv"), info)
    write_tsv(file.path(path, "summary.tsv"),
              data.frame(term = id, ranked = length(metric), hits = length(hits), computed_es = actual,
                         reported_es = reported, marker_rank = marker, exponent = power))
}
# DOSE's complete ranking and curated sets. Use the first four sets of
# contrasting overlap sizes in release order, avoiding ambiguous identifier conversions.
stopifnot(identical(load(file.path(source_dir, "geneList.rda")), "geneList"))
stopifnot(identical(load(file.path(source_dir, "DGN_PATHID2EXTID.rda")), "DGN_PATHID2EXTID"))
stopifnot(length(geneList) == 12495L, !anyDuplicated(names(geneList)), !is.unsorted(-geneList))
counts <- vapply(DGN_PATHID2EXTID, function(x) sum(unique(x) %in% names(geneList)), 0L)
for (n in c(15, 50, 150, 400)) {
    id <- names(which(counts >= n & counts < 2 * n))[1L]
    stopifnot(!is.na(id))
    make_case(paste0("dose-", n), geneList, DGN_PATHID2EXTID[[id]], id, 1)
}
small <- c(a = 5, b = 4, c = 2, d = 2, e = 0, f = -1, g = -3, h = -6)
make_case("positive", small, c("a", "a", "b", "d", "unranked"), "P", 1)
make_case("negative", small, c("h", "g", "d"), "N", 2)
make_case("unweighted", small, c("e", "a", "c"), "U", 0)
make_case("closest", small, c("a", "b", "h"), "C", 0.5, 0.13)
make_case("tie", c(a = 2, b = 1, c = -1, d = -2), c("b", "c"), "T", 0, 0)
# One output per input label. Keep an explicit missing-value sentinel.
value <- readLines(file.path(dest, "input.txt"), encoding = "UTF-8")
value[value == "<missing>"] <- NA_character_
for (kind in c("class", "word", "literal")) {
    pattern <- switch(kind, class = "[^-]+", word = "[A-Za-z0-9_]+", literal = stringr::fixed(".*"))
    m <- stringr::str_extract(value, pattern)
    writeLines(ifelse(is.na(value), "<missing>", ifelse(is.na(m), "<none>", m)),
               file.path(dest, paste0(kind, ".txt")), useBytes = TRUE)
}
