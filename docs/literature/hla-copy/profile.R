# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check of both settings using only the published depth statistics.
# R's t.test supplies the confidence limits around the mean, not the median.
args <- commandArgs(trailingOnly = TRUE)
x <- read.delim(args[1], check.names = FALSE)
stopifnot(nrow(x) == 92)
use <- !duplicated(x$binNum)
purity <- 0.8
fraction <- x$TumorCov_type1 / (x$TumorCov_type1 + x$TumorCov_type2)
options(digits = 17)
for (ploidy in c(1.8, 2)) {
    copies <- function(log.depth, weight = 0.5) {
        adjusted <- 2^log.depth * (ploidy + 2 * (1 / purity - 1))
        adjusted * weight - (1 / purity - 1)
    }
    estimates <- data.frame(
        nAcombined = copies(x$logRcombined, fraction),
        nBcombined = copies(x$logRcombined, 1 - fraction),
        nAcombinedBin = copies(x$binlogRCombined, fraction),
        nBcombinedBin = copies(x$binlogRCombined, 1 - fraction),
        nAsep = copies(x$logR_type1), nAsepBin = copies(x$binlogRtype1),
        nBsep = copies(x$logR_type2), nBsepBin = copies(x$binlogRtype2)
    )
    columns <- c("combined", "combinedBin", "sep", "sepBin")
    modes <- c("withBAF", "withBAFBin", "withoutBAF", "withoutBAFBin")
    fields <- numeric()
    for (k in 1:2) {
        for (j in seq_along(columns)) {
            v <- estimates[[paste0("n", LETTERS[k], columns[j])]]
            if (endsWith(columns[j], "Bin")) v <- v[use]
            key <- paste0("HLA_type", k, "copyNum_", modes[j])
            values <- c(median(v), as.numeric(t.test(v)$conf.int))
            names(values) <- paste0(key, c("", "_lower", "_upper"))
            fields <- c(fields, values)
        }
    }
    write.table(estimates, file.path(args[2], paste0("sites", ploidy)), sep = "\t",
                row.names = FALSE, quote = FALSE)
    write.table(t(fields), file.path(args[2], paste0("pred", ploidy)), sep = "\t",
                row.names = FALSE, quote = FALSE)
}
