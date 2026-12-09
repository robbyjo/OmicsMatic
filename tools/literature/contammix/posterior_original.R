# Export the original package's pre-update proportions and likelihoods on a small
# private M/N control. R_LIBS_USER selects the installation of the pinned package.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
    stop("Usage: posterior_original.R matrix.mn trace.tsv chains iterations alpha seed")
}
library(contamMix)
input <- args[[1L]]
output <- args[[2L]]
nchains <- as.integer(args[[3L]])
iterations <- as.integer(args[[4L]])
alpha <- as.numeric(args[[5L]])
seed <- as.integer(args[[6L]])
stopifnot(file.exists(input), !file.exists(output), nchains >= 1L, iterations >= 1L,
          is.finite(alpha), alpha > 0, !is.na(seed))
options(mc.cores = 1L)
set.seed(seed)
counts <- read.table(input, comment.char = "", fill = TRUE, stringsAsFactors = FALSE)
fit <- runChains(contamMix:::x_loadMNtable(counts), nchains, iterations,
                 alpha = alpha, recordAll = TRUE)
con <- file(output, open = "wt")
tryCatch({
    for (chain in seq_along(fit$chains)) {
        draws <- fit$chains[[chain]]
        templates <- ncol(draws) - 1L
        stopifnot(nrow(draws) == iterations, templates >= 2L,
                  identical(colnames(draws), c("lik", as.character(seq_len(templates) - 1L))))
        if (chain == 1L) {
            writeLines(paste(c("chain", "iteration", "authentic", "log_likelihood",
                               paste0("contaminant_", seq_len(templates - 1L))), collapse = "\t"), con)
        }
        cols <- c(2L, 1L, seq.int(3L, ncol(draws)))
        vals <- lapply(cols, function(j) sprintf("%.17g", draws[, j]))
        lines <- do.call(paste, c(list(chain, seq_len(iterations)), vals, sep = "\t"))
        writeLines(lines, con)
    }
}, finally = close(con))
