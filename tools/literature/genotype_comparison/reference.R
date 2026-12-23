# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base-R checks for genotype contrasts, Fisher probabilities and ranked groups.
options(digits = 17, warn = 2)
read_table <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE,
                                         quote = "", na.strings = character(), comment.char = "")
write_table <- function(x, file) write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)
counts <- read_table("counts.tsv")
compare <- function(i) {
    obs <- as.matrix(counts[c(1, i), c("wt", "hetero", "homo")])
    test <- suppressWarnings(chisq.test(obs, correct = FALSE))
    data.frame(label = counts$cohort[i], chi2 = unname(test$statistic),
               df = unname(test$parameter), p = test$p.value,
               log_p = pchisq(test$statistic, 2, lower.tail = FALSE, log.p = TRUE),
               minimum = min(test$expected), sparse = sum(test$expected < 5),
               as.data.frame(t(as.vector(t(test$expected)))))
}
write_table(do.call(rbind, lapply(2:nrow(counts), compare)), "r-contrasts.tsv")

fisher <- function(total, wt, carrier) {
    table <- rbind(c(wt, carrier), c(total[1] - wt, sum(total[2:3]) - carrier))
    fisher.test(table, alternative = "two.sided")$p.value
}
totals <- unlist(counts[1, 2:4])
f <- read_table("top.tsv")
f$probability <- mapply(function(a, b) fisher(totals, a, b), f$wt, f$carriers)
write_table(f, "r-top.tsv")

# Preserve the score table's order when sums tie. The authors use bins of 30.
calls <- read_table("calls.tsv")
scores <- read_table("scores.tsv")
calls <- calls[calls$normal_control == FALSE, ]
stopifnot(!anyDuplicated(calls$tumor_id), !anyDuplicated(scores$tumor_id),
          setequal(calls$tumor_id, scores$tumor_id))
score <- scores$v3_2 + scores$v3_13
idx <- order(-score, method = "radix")
g <- factor(calls$gdel[match(scores$tumor_id[idx], calls$tumor_id)], levels = c("wt", "hetero", "homo"))
size <- 30L
bin <- (seq_along(g) - 1L) %/% size + 1L
cells <- unclass(table(bin, g))
write_table(data.frame(bin = seq_len(nrow(cells)), cells,
                       max = tapply(score[idx], bin, max), min = tapply(score[idx], bin, min)), "r-bins.tsv")
stopifnot(all(colSums(cells) == totals))
write_table(data.frame(p = fisher(totals, cells[1,1], sum(cells[1,2:3]))), "r-ranked.tsv")
cat(R.version.string, "\n")
