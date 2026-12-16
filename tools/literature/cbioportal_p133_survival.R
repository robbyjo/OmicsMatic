# Independent reproduction of Li et al. Extended Data Fig. 10a with R survival.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
library(survival)
x <- read.delim(args[1], stringsAsFactors = FALSE)
x$group <- factor(x$group, levels = c("low", "high"))
stopifnot(nrow(x) == 99L, length(unique(x$patient_id)) == 99L)
dir.create(args[2], recursive = TRUE, showWarnings = FALSE)
save_tsv <- function(name, values) {
    write.table(values, file.path(args[2], name), sep = "\t", row.names = FALSE, quote = FALSE)
}
options(digits = 17)
response <- Surv(x$months, x$event)
fit <- survfit(response ~ group, data = x, conf.type = "log")
s <- summary(fit, censored = TRUE)
curve <- data.frame(group = sub("group=", "", s$strata), months = s$time, at_risk = s$n.risk,
                    deaths = s$n.event, censored = s$n.censor, survival = s$surv,
                    lower95 = s$lower, upper95 = s$upper)
save_tsv("r-km.tsv", curve)
test <- survdiff(response ~ group, data = x, rho = 0)
ph <- coxph(response ~ group, data = x, ties = "efron")
ci <- exp(confint(ph))
summary <- data.frame(hazard_ratio = unname(exp(coef(ph))), lower95 = ci[1], upper95 = ci[2],
                      logrank_p = pchisq(test$chisq, df = 1, lower.tail = FALSE),
                      logrank_chisq = test$chisq, cox_coef = unname(coef(ph)),
                      cox_se = sqrt(vcov(ph)[1]), sample_n = nrow(x), deaths = sum(x$event),
                      r_version = as.character(getRversion()), survival_version = as.character(packageVersion("survival")))
save_tsv("r-summary.tsv", summary)
stopifnot(round(summary$hazard_ratio, 1) == 2.6,
          round(summary$lower95, 1) == 1.2,
          round(summary$upper95, 1) == 5.5,
          round(summary$logrank_p, 3) == 0.012)
