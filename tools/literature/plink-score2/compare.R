# Independent comparison of the quantities defined by the authors' correlator.R.
# Use the PLINK .sscore itself, never a Java-derived score or R seed state.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
p <- read.delim(args[1], check.names = FALSE, comment.char = "", colClasses = "character")
stopifnot(all(c("PHENO1", "SCORE1_SUM") %in% names(p)))
i <- !is.na(p$PHENO1) & p$PHENO1 != "-9"
x <- as.numeric(p$SCORE1_SUM[i])
y <- as.numeric(p$PHENO1[i])
stopifnot(all(is.finite(x)), all(y %in% c(1, 2)))
set.seed(as.integer(args[2]), kind = "Mersenne-Twister", sample.kind = "Rejection")
s <- sd(replicate(1000L, cor(x[sample.int(length(x), replace = TRUE)], y)^2))
fit <- cor.test(y, x)
roc <- pROC::roc(y, x, quiet = TRUE)
ci <- pROC::ci.auc(roc, method = "delong")
tab <- data.frame(n = length(y), controls = sum(y == 1), cases = sum(y == 2),
                  missing = sum(!i), correlation = cor(y, x), correlation_sq = cor(y, x)^2,
                  corr_p = fit$p.value, corr_sq_sd = s, seed = as.integer(args[2]),
                  resamples = 1000L, direction = roc$direction, AUC = as.numeric(pROC::auc(roc)),
                  CI_LOW = as.numeric(ci[1]), CI_HIGH = as.numeric(ci[3]))
options(digits = 17)
write.table(tab, args[3], sep = "\t", row.names = FALSE, quote = FALSE)
