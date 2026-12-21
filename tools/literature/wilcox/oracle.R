# SPDX-License-Identifier: GPL-3.0-or-later
# Export the ordered human map. Optionally check an audit's symbols.tsv too.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 1:2, !file.exists(args[1]),
          as.character(packageVersion("HGNChelper")) == "0.8.9")
h <- as.data.frame(HGNChelper::hgnc.table)[, c("Symbol", "Approved.Symbol")]
stopifnot(!anyNA(h), !any(grepl("[\t\r\n]", unlist(h))))
write.table(h, args[1], sep="\t", row.names=FALSE, quote=FALSE, eol="\n")
if (length(args) == 2) {
    s <- read.delim(args[2], colClasses="character", check.names=FALSE,
                    na.strings=character(), quote="\"", comment.char="")
    stopifnot(identical(names(s), c("Gene", "Approved", "Suggested.Symbol")),
              nrow(s) > 0, !anyDuplicated(s$Gene))
    ref <- HGNChelper::checkGeneSymbols(s$Gene)
    expected <- ifelse(is.na(ref$Suggested.Symbol), "NA", ref$Suggested.Symbol)
    stopifnot(identical(ref$x, s$Gene), identical(as.character(ref$Approved), s$Approved),
              identical(expected, s$Suggested.Symbol))
    cat("Matched", nrow(s), "labels,", sum(!ref$Approved), "unapproved,",
        sum(is.na(ref$Suggested.Symbol)), "unmapped\n")
}
