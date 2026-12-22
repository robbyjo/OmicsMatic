# SPDX-License-Identifier: GPL-3.0-or-later
# In an empty directory, run Rscript --vanilla /path/to/reference.R
suppressPackageStartupMessages(library(logistf))
stopifnot(packageDescription("logistf")$Version == "1.26.0")
options(digits = 17, warn = 2)
cat(R.version.string, "logistf", packageDescription("logistf")$Version, "\n")
write_tsv <- function(d, path) {
    if (file.exists(path)) stop(paste("Existing file", path))
    write.table(d, path, row.names = FALSE, sep = "\t", quote = FALSE, na = "NA")
}

set.seed(39332408)
n <- 480
cn <- sample(rep(c(1, 2, 3), c(41, 385, 54)))
a <- rnorm(n)
b <- rbinom(n, 1, .46)
x <- cn - 2
d <- data.frame(cn, a, b,
                disease = rbinom(n, 1, plogis(-2 + .45*a - .25*b + 1.1*abs(x))),
                rare = rbinom(n, 1, plogis(-3.1 - .22*a + .3*b + 1.4*(x == -1))),
                height = rnorm(n) + .51*x, mass = rnorm(n) - .6*(x == 1))
d$rare[cn == 3] <- 0
d$mass[1:3] <- NA
d$rare[11:15] <- NA
d$cn[16:20] <- NA
d$b[21:22] <- NA
write_tsv(d, "design.tsv")

results <- list()
for (trait in c("disease", "rare", "height", "mass")) {
    binary <- trait %in% c("disease", "rare")
    codes <- list(M = c(-1,0,1), U = c(1,0,1), DEL = c(1,0,NA), DUP = c(NA,0,1))
    for (model in names(codes)) {
        data <- data.frame(y = d[[trait]], z = codes[[model]][d$cn])
        if (binary) data <- cbind(data, d[c("a", "b")])
        data <- na.omit(data)
        if (binary) {
            fit <- logistf(y ~ z + a + b, data = data, plconf = 2,
                           control = logistf.control(maxit = 100, maxstep = 10))
            beta <- coef(fit)[2]
            se <- sqrt(fit$var[2,2])
            lower <- fit$ci.lower[2]
            upper <- fit$ci.upper[2]
            p <- fit$prob[2]
        } else {
            fit <- lm(y ~ z, data = data)
            s <- summary(fit)$coefficients[2,]
            beta <- s[1]
            se <- s[2]
            lower <- beta - 1.96 * se
            upper <- beta + 1.96 * se
            p <- s[4]
        }
        stopifnot(is.finite(p), p > 0, se > 0, lower < beta, upper > beta)
        results[[length(results)+1]] <- data.frame(
            trait, family = if (binary) "binary" else "quantitative", model,
            n = nrow(data), cases = if (binary) sum(data$y) else NA,
            estimate = beta, std_error = se, lower95 = lower, upper95 = upper, p_value = p)
    }
}
all <- do.call(rbind, results)
write_tsv(all, "reference.tsv")
print(all[,c("trait","model","n","cases","p_value")], digits = 4, row.names = FALSE)
