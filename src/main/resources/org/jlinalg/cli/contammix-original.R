# SPDX-License-Identifier: GPL-3.0-or-later
# This driver uses the installed, source-pinned package's parser, sampler and analysis.
a <- commandArgs(trailingOnly = TRUE)
.libPaths(c(a[1], readLines(file.path(dirname(a[1]), "r-library-paths")), .libPaths()))
missing <- c("contamMix", "coda", "getopt")[!vapply(c("contamMix", "coda", "getopt"),
    requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
    message("SKIP3. Restore missing R dependencies: ", paste(missing, collapse = ", "))
    quit(status = 3)
}
suppressPackageStartupMessages(library(contamMix, lib.loc = a[1]))
options(mc.cores = as.integer(a[7]))
if (as.integer(a[7]) > 1L) RNGkind("L'Ecuyer-CMRG")
set.seed(as.integer(a[6]))
warn <- character()
fit <- function() {
    x <- read.table(a[2], comment.char = "", fill = TRUE, stringsAsFactors = FALSE,
                    row.names = NULL, quote = "")
    if (nrow(x) < 2L) stop("No informative reads. Check the consensus alignment, panel and quality filters.")
    if (ncol(x) < 5L || (ncol(x) - 1L) %% 2L != 0L || tail(x[[1]], 1L) != "#error:")
        stop("Expected one read name and M,N per prototype, followed by an #error: footer.")
    rows <- x[-nrow(x), -1L, drop = FALSE]
    if (!all(vapply(rows, is.numeric, logical(1))) ||
        any(!is.finite(as.matrix(rows))) || any(rows < 0) || any(rows != floor(as.matrix(rows))))
        stop("Expected nonnegative integer M,N values for every read and prototype.")
    footer <- as.numeric(x[nrow(x), 2:3])
    if (any(!is.finite(footer)) || any(footer < 0) || footer[2] != floor(footer[2]))
        stop("Expected a finite error rate and nonnegative invariant-base count in the #error: footer.")
    if (footer[2] == 0) warning("No invariant-base observations. Review the panel and reads before interpreting the inferred error rate.")
    dat <- contamMix:::x_loadMNtable(x)
    dat$samFn <- "input"
    posterior <- runChains(dat, nChains = as.integer(a[4]), nIter = as.integer(a[3]),
                           alpha = as.numeric(a[5]))
    analysis <- contamMix:::x_AnalyzeChains(posterior$chains)
    # Preserve the source-formatted line with the upstream display precision.
    capture.output(contamMix:::print.contamMix(posterior, tabDelim = TRUE), file = "original-summary.tsv")
    psrf <- c(NA_real_, NA_real_)
    if (length(posterior$chains) > 1L) {
        psrf <- as.numeric(coda::gelman.diag(analysis$mcmcObj)$psrf)
        if (any(!is.finite(psrf)) || psrf[1L] > 1.1)
            warning("Gelman-Rubin diagnostic is unavailable or exceeds 1.1. Increase --iterations and inspect the chains before interpreting the estimate.")
    } else {
        warning("One chain cannot supply a between-chain convergence diagnostic. Use --chains 3 for convergence assessment.")
    }
    options(digits = 17)
    tab <- function(obj, path) write.table(obj, path, sep = "\t", row.names = FALSE, quote = FALSE)
    tab(data.frame(informative_reads = nrow(dat$mnMatrix), prototypes = dat$numMT,
                   invariant_bases = footer[2], error_rate = dat$e, discarded_burnin = analysis$burnIn,
                   authentic_map = analysis$MAP, authentic_lower = analysis$ci[1L], authentic_upper = analysis$ci[2L],
                   contamination_map = 1 - analysis$MAP, contamination_lower = 1 - analysis$ci[2L],
                   contamination_upper = 1 - analysis$ci[1L], gelman = psrf[1L], gelman_upper = psrf[2L]),
        "summary.tsv")
    traces <- lapply(seq_along(posterior$chains), function(i) {
        ch <- posterior$chains[[i]]
        data.frame(chain = i, iteration = seq_len(nrow(ch)), log_likelihood = ch[, "lik"], authentic = ch[, "0"])
    })
    tab(do.call(rbind, traces), "trace.tsv")
    if (a[8] == "true") {
        grDevices::pdf("diagnostics.pdf", width = 4, height = 6, pointsize = 10)
        on.exit(grDevices::dev.off(), add = TRUE)
        par(mfrow = c(3, 1), mar = c(4, 4, 1, 1))
        contamMix:::plot.contamMix(posterior)
    }
}
withCallingHandlers(fit(), warning = function(w) {
    warn <<- unique(c(warn, conditionMessage(w)))
    invokeRestart("muffleWarning")
})
writeLines(warn, "upstream-warnings.txt")
