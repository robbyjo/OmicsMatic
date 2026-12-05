# Original-release fixed AAString matching on each explicitly supplied target.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L, as.character(packageVersion("Biostrings")) == "2.60.2")
suppressPackageStartupMessages(library(Biostrings))
proteins <- readAAStringSet(args[[1]])
queries <- read.delim(args[[2]], colClasses="character", check.names=FALSE,
                      na.strings=character(), quote="", comment.char="")
stopifnot(!anyDuplicated(names(proteins)),
          identical(names(queries), c("query_id", "protein_id", "peptide")))
out <- file(args[[3]], open="wt", encoding="UTF-8")
writeLines("input_row\tquery_id\tprotein_id\tpeptide\tstart\tend\tstatus", out)
for (i in seq_len(nrow(queries))) {
    entry <- queries[i, ]
    locations <- matchPattern(AAString(entry$peptide), proteins[[entry$protein_id]],
                              max.mismatch=0L, with.indels=FALSE, fixed=TRUE)
    n <- length(locations)
    result <- data.frame(input_row=i, query_id=entry$query_id, protein_id=entry$protein_id,
                         peptide=entry$peptide, start=if (n) start(locations) else NA_integer_,
                         end=if (n) end(locations) else NA_integer_,
                         status=if (n == 0L) "unmatched" else if (n == 1L) "matched" else "multiple")
    write.table(result, out, sep="\t", quote=FALSE, col.names=FALSE, row.names=FALSE, na="")
}
close(out)
