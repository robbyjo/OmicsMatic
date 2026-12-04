#!/usr/bin/env Rscript
# Same sample-level models and rank-sum comparison as the deposited adrenal notebook.
statistics <- function(scores, sex) {
    tab <- data.frame(CholSource = as.numeric(scores["CholSource", ]), CholConsum = as.numeric(scores["CholConsum", ]))
    fit <- lm(CholSource ~ CholConsum, data = tab)
    cf <- summary(fit)
    test <- cor.test(tab$CholConsum, tab$CholSource)
    w <- wilcox.test(resid(fit)[sex == "Male"], resid(fit)[sex == "Female"])
    list(correlation = unname(test$estimate), correlation_t = unname(test$statistic), correlation_df = unname(test$parameter),
         correlation_p = test$p.value, correlation_ci = unname(test$conf.int),
         lm_coefficients = as.list(coef(fit)), lm_standard_errors = as.list(cf$coefficients[, 2]),
         lm_t_values = as.list(cf$coefficients[, 3]), lm_p_values = as.list(cf$coefficients[, 4]),
         lm_residual_quantiles = unname(quantile(resid(fit))), lm_residual_sigma = cf$sigma, lm_residual_df = df.residual(fit),
         lm_r_squared = cf$r.squared, lm_adjusted_r_squared = cf$adj.r.squared,
         lm_f = as.list(cf$fstatistic), lm_f_p = pf(cf$fstatistic[1], cf$fstatistic[2], cf$fstatistic[3], lower.tail = FALSE),
         wilcoxon_male_vs_female_W = unname(w$statistic), wilcoxon_male_vs_female_p = w$p.value)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    stopifnot(length(args) == 3L)
    scores <- read.delim(args[1], check.names = FALSE)
    metadata <- read.delim(gzfile(args[2]), check.names = FALSE)
    index <- match(scores$sample_id, metadata$external_id)
    stopifnot(!anyNA(index), !anyDuplicated(scores$sample_id), !anyDuplicated(metadata$external_id),
              setequal(scores$sample_id, metadata$external_id), all(metadata$SEX[index] %in% c(1, 2)))
    sex <- ifelse(metadata$SEX[index] == 1, "Male", "Female")
    result <- statistics(t(as.matrix(scores[c("CholSource", "CholConsum")])), sex)
    jsonlite::write_json(result, args[3], pretty = TRUE, auto_unbox = TRUE, digits = 16)
}
