# Independent check of the released sorted-cell classification tables using base R.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
results <- list()
for (ploidy in c("diploid", "tetraploid")) {
    path <- file.path(args[1], paste0(ploidy, "_identification_exp.tsv.gz"))
    calls <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    stopifnot(all(calls[["IS-S-PHASE"]] %in% c("True", "False")))
    actual_s <- calls$TRUE_PHASE %in% c("earlyS", "midS", "lateS")
    correct <- (calls[["IS-S-PHASE"]] == "True") == actual_s
    fractions <- aggregate(correct, list(population = calls$POPULATION, method = calls$METHOD,
                                         phase = calls$TRUE_PHASE), mean)
    pooled <- aggregate(as.integer(correct), list(method = calls$METHOD, phase = calls$TRUE_PHASE), sum)
    for (row in seq_len(nrow(pooled))) {
        method <- pooled$method[row]
        phase <- pooled$phase[row]
        rates <- fractions$x[fractions$method == method & fractions$phase == phase]
        n <- sum(calls$METHOD == method & calls$TRUE_PHASE == phase)
        qs <- quantile(rates, c(0.25, 0.5, 0.75), names = FALSE, type = 7)
        results[[length(results) + 1L]] <- data.frame(ploidy, method, phase, n, correct = pooled$x[row],
                avg = mean(rates), p25 = qs[1], median = qs[2], p75 = qs[3])
    }
}
options(digits = 16)
write.table(do.call(rbind, results), stdout(), quote = FALSE, sep = "\t", row.names = FALSE)
