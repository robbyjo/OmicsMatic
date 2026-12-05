# Generate direct Biostrings::reverseComplement(matrix) software oracles.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
originals <- args[1L]
out <- args[2L]
stopifnot(!file.exists(out), dir.create(out))
suppressPackageStartupMessages(library(Biostrings))
stopifnot(args[3L] %in% c("2.80.0","2.60.2"), as.character(packageVersion("Biostrings")) == args[3L])
env <- new.env()
load(file.path(originals, "HNF4alpha.rda"), envir=env)
data("HNF4alpha", package="Biostrings")
stopifnot(identical(as.character(env$HNF4alpha), as.character(HNF4alpha)),
          identical(names(env$HNF4alpha), names(HNF4alpha)), length(HNF4alpha) == 71L)

ctcf <- jsonlite::fromJSON(file.path(originals, "MA0139.1.json"))
stopifnot(ctcf$matrix_id == "MA0139.1", ctcf$species$tax_id == 9606L)
counts <- do.call(rbind, ctcf$pfm[c("A", "C", "G", "T")])
stopifnot(identical(dim(counts), c(4L,19L)))
colnames(counts) <- paste0("pos", seq_len(ncol(counts)))
hnf <- Biostrings::PWM(HNF4alpha)
colnames(hnf) <- as.character(seq_len(ncol(hnf)))

numeric.text <- function(x) {
    if (is.nan(x)) return("NaN")
    if (is.na(x)) return("NA")
    sprintf("%.17g", x)
}
dump.matrix <- function(x, path) {
    positions <- colnames(x)
    if (is.null(positions)) positions <- rep("", ncol(x))
    header <- paste(c("base", positions), collapse="\t")
    lines <- vapply(seq_len(nrow(x)), function(i) {
        paste(c(rownames(x)[i], vapply(x[i, ], numeric.text, character(1))), collapse="\t")
    }, character(1))
    writeLines(c(header, lines), path, useBytes=TRUE)
}
edge <- matrix(c(NA_real_, NaN, 0, -0.0, Inf, -Inf, 2^-52, 1.23e-92, -7.125),
               nrow=3, dimnames=list(c("G", "A", "A"), c("7", "7", "α")))
cases <- list(hnf4alpha_pwm=hnf, ctcf_observed_counts=counts,
              ctcf_position_frequencies=sweep(counts, 2L, colSums(counts), "/"),
              reordered_duplicate_labels=edge,
              one_column=matrix(c(1, 3, -7, 9), 4, dimnames=list(c("A","C","G","T"),"p")),
              single_row=matrix(c(0, 4.25, -9.5), 1, dimnames=list("A", c("1","2","3"))),
              one_cell=matrix(3, 1, dimnames=list("T","p")),
              zero_rows=matrix(numeric(), 0, 3,dimnames=list(NULL,c("a","b","c"))),
              zero_columns=matrix(numeric(), 4, 0,dimnames=list(c("A","C","G","T"),NULL)),
              zero_by_zero=matrix(numeric(), 0, 0))
# The article repositories ship the same fourteen original position-by-base matrices.
# Follow the authors' read.table, transpose and row-name assignment before taking the reverse.
paper.files <- sort(list.files(originals, pattern="_freqs[.]txt$", full.names=TRUE))
stopifnot(length(paper.files) == 14L)
for (file in paper.files) {
    x <- as.matrix(t(read.table(file, header=FALSE, sep=" ")))
    stopifnot(is.numeric(x), nrow(x) == 4L, ncol(x) > 0L)
    rownames(x) <- c("A", "C", "G", "T")
    cases[[paste0("paper_", sub("_freqs[.]txt$", "", basename(file)))]] <- x
}
for (name in names(cases)) {
    x <- cases[[name]]
    rx <- Biostrings::reverseComplement(x)
    stopifnot(identical(dimnames(rx), dimnames(x)), identical(Biostrings::reverseComplement(rx), x))
    dump.matrix(x, file.path(out, paste0(name,".input.tsv")))
    dump.matrix(rx, file.path(out, paste0(name,".direct.tsv")))
}
writeLines(c(paste("Biostrings",packageVersion("Biostrings")), R.version.string,
             as.character(packageDescription("Biostrings")$git_last_commit)),
           file.path(out,"runtime.txt"))
