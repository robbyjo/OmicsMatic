# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
edition <- args[[1L]]
fail <- function(code, msg) {
    message("rtracklayer: ", msg)
    quit(save="no", status=code)
}
deps <- c("rtracklayer", "GenomicRanges", "IRanges", "S4Vectors")
for (pkg in deps) {
    if (!requireNamespace(pkg, quietly=TRUE)) fail(3L, paste("Missing R package", pkg))
}
actual <- as.character(utils::packageVersion("rtracklayer"))
if (actual != edition) fail(3L, paste("Requested rtracklayer", edition, "but loaded", actual))
options(scipen=999)
input <- args[[2L]]
chain_file <- args[[3L]]
exclude <- args[[4L]]
output <- args[[5L]]
write_tsv <- function(x, name) {
    utils::write.table(x, file.path(output, name), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}
run <- function() {
    field_counts <- utils::count.fields(input, sep="\t", quote="", comment.char="",
                                        blank.lines.skip=FALSE)
    if (!length(field_counts) || any(field_counts != field_counts[1L])) {
        stop("Provide a TSV header and an equal number of tab-separated fields on every row")
    }
    tab <- utils::read.delim(input, quote="", comment.char="", na.strings=character(),
                            check.names=FALSE, colClasses="character", row.names=NULL,
                            blank.lines.skip=FALSE, fill=FALSE, fileEncoding="UTF-8")
    key <- c("id", "chrom", "start", "end", "strand")
    nm <- names(tab)
    if (!identical(head(nm, 5L), key) || any(!nzchar(nm)) || anyDuplicated(nm)) {
        stop("Expected unique header id, chrom, start, end, strand followed by optional named metadata")
    }
    extra <- nm[-seq_len(5L)]
    reserved <- c("input_row", "hit", "mappings", "seqnames", "ranges", "width", "element",
                  "elements", "seqlevels", "seqlengths", "isCircular", "genome")
    if (any(extra %in% reserved)) stop("Rename metadata that collides with reserved result or GRanges fields")
    coord <- function(x) {
        if (any(!grepl("^[0-9]+$", x))) stop("Use whole-number, 1-based closed coordinates")
        result <- suppressWarnings(as.integer(x))
        if (anyNA(result)) stop("Coordinates exceed the original 32-bit IRanges limits")
        result
    }
    start <- coord(tab$start)
    end <- coord(tab$end)
    if (any(start < 1L | as.double(start) > as.double(end) + 1) ||
        any(!nzchar(tab$chrom)) || any(!tab$strand %in% c("+","-","*"))) {
        stop("Supply chromosome, start >= 1, end >= start - 1 and strand +, - or *")
    }
    q <- GenomicRanges::GRanges(tab$chrom, IRanges::IRanges(start, end), strand=tab$strand)
    names(q) <- tab$id
    for (i in seq_along(extra)) S4Vectors::mcols(q)[[paste0("field", i)]] <- tab[[extra[i]]]
    # The C reader tests strstr() on either chromosome. TAB cannot occur inside a chain token.
    # as.character(NULL) is character(0), which cannot be indexed by the upstream C reader.
    chain <- rtracklayer::import.chain(chain_file, exclude=if (exclude == "none") "\t" else exclude)
    mapped <- rtracklayer::liftOver(q, chain)
    count <- lengths(mapped)
    if (!identical(length(count), nrow(tab))) stop("Original result lost input groups")
    rows <- rep(seq_len(nrow(tab)), count)
    hits <- unlist(mapped, use.names=FALSE)
    result <- data.frame(input_row=rows, id=tab$id[rows], hit=sequence(count),
                         chrom=as.character(GenomicRanges::seqnames(hits)),
                         start=BiocGenerics::start(hits), end=BiocGenerics::end(hits),
                         strand=as.character(GenomicRanges::strand(hits)), check.names=FALSE)
    for (i in seq_along(extra)) {
        transferred <- if (length(rows)) S4Vectors::mcols(hits)[[paste0("field", i)]] else character()
        if (!identical(transferred, tab[[extra[i]]][rows])) stop("Original metadata transfer mismatch")
        result[[extra[i]]] <- transferred
    }
    write_tsv(result, "ranges.tsv")
    write_tsv(data.frame(input_row=seq_len(nrow(tab)), id=tab$id, mappings=as.integer(count)), "counts.tsv")
    write_tsv(data.frame(key=c("R", deps, "exclude", "input_rows", "hits", "unmapped", "multiple_hits"),
                         value=c(as.character(getRversion()),
                                 vapply(deps, function(p) as.character(utils::packageVersion(p)), ""),
                                 exclude, nrow(tab), length(rows), sum(count==0L), sum(count>1L))),
              "settings.tsv")
    notes <- character()
    if (any(count==0L)) notes <- c(notes, sprintf("%d input rows have no mapped range. Verify the chain direction and chromosome labels.", sum(count==0L)))
    if (any(count>1L)) notes <- c(notes, sprintf("%d input rows have multiple mapped intervals; all returned blocks are retained in original order.", sum(count>1L)))
    if (length(notes)) writeLines(notes, file.path(output,"source-warnings.txt"))
}
tryCatch(run(), error=function(e) fail(2L, conditionMessage(e)))
