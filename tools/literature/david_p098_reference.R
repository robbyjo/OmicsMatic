# Independent base R distribution calculations using the authors' original margins.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2L]))
d <- read.delim(args[1L], check.names = FALSE, stringsAsFactors = FALSE)
hit <- d[["Count"]]
draw <- d[["List Total"]]
annotated <- d[["Pop Hits"]]
unannotated <- d[["Pop Total"]] - annotated
out <- data.frame(
    sheet_row = d$sheet_row,
    exact_ease = phyper(hit - 2L, annotated, unannotated, draw - 1L, lower.tail = FALSE),
    mass_at_reduced_hits = dhyper(hit - 1L, annotated, unannotated, draw - 1L),
    exact_fisher = phyper(hit - 1L, annotated, unannotated, draw, lower.tail = FALSE),
    fold_enrichment = (hit / draw) / (annotated / (annotated + unannotated))
)
options(digits = 17)
write.table(out, args[2L], sep = "\t", quote = FALSE, row.names = FALSE)
