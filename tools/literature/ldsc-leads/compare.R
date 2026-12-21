# Independent base R calculations for the two published sets of lead counts.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
d <- read.delim(args[1], stringsAsFactors = FALSE, check.names = FALSE)
options(digits = 17)
fit <- lm(h2_obs ~ n_independent_leads, data = d, na.action = na.fail)
s <- summary(fit)
x <- d$n_independent_leads
limits <- data.frame(n_independent_leads = seq(min(x), max(x), length.out = 80L))
ci <- predict(fit, newdata = limits, interval = "confidence", level = .95)
z <- qnorm(.975)
emit <- function(v, file) {
    write.table(v, file.path(args[2], paste0(file, ".tsv")), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = TRUE)
}
emit(data.frame(intercept = coef(fit)[1], slope = coef(fit)[2], pearson_r = cor(x,d$h2_obs),
                r_squared = s$r.squared, residual_se = s$sigma, slope_se = s$coefficients[2,2],
                intercept_se = s$coefficients[1,2]), "summary")
emit(data.frame(trait = d$trait, lower_se = d$h2_obs - d$h2_obs_se, upper_se = d$h2_obs + d$h2_obs_se,
                lower_95 = d$h2_obs - z * d$h2_obs_se, upper_95 = d$h2_obs + z * d$h2_obs_se,
                fitted = fitted(fit), residual = residuals(fit)), "points")
emit(data.frame(limits, fitted = ci[,1], lower_95 = ci[,2], upper_95 = ci[,3]), "curve")
cat(R.version.string, "\n")
