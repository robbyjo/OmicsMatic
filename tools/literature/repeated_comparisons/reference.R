# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R check for balanced visits with possibly unequal arm sizes.
options(digits=17, warn=2)
Sys.setlocale("LC_COLLATE", "C")
write_tsv <- function(x, path) {
    write.table(x, path, sep="\t", row.names=FALSE, quote=FALSE)
}

# Use QR nested-model comparisons on orthonormal contrasts of the visit profiles.
omnibus <- function(y, arm, gg) {
    n <- nrow(y)
    k <- ncol(y)
    g <- nlevels(arm)
    contrasts <- qr.Q(qr(contr.helmert(k)))
    z <- y %*% contrasts
    design <- if (g > 1) model.matrix(~arm, contrasts.arg=list(arm="contr.sum")) else matrix(1, n, 1)
    residuals <- as.matrix(lm.fit(design, z)$residuals)
    sse <- sum(residuals^2)
    df <- (n-g)*(k-1)
    roots <- eigen(crossprod(residuals), symmetric=TRUE, only.values=TRUE)$values
    epsilon <- if (gg) sum(roots)^2 / ((k-1)*sum(roots^2)) else 1
    effect <- function(term, ss, df1, error=sse, df2=df, e=epsilon) {
        f <- (ss/df1)/(error/df2)
        data.frame(term=term, ss=ss, df=df1, ms=ss/df1, error_ss=error, error_df=df2,
                   error_ms=error/df2, F=f, p=pf(f, df1*e, df2*e, lower.tail=FALSE),
                   epsilon=e, tested_df=df1*e, tested_error_df=df2*e)
    }
    # Suppress the intercept in the sum-coded design to constrain the
    # equally weighted mean profile across groups to zero in contrast space.
    reduced <- if (g == 1) z else lm.fit(design[, -1, drop=FALSE], z)$residuals
    b <- effect("B", sum(reduced^2)-sse, k-1)
    if (g == 1) return(b)
    a <- anova(lm(I(rowSums(y)/sqrt(k)) ~ arm))
    rbind(effect("A", a[1,"Sum Sq"], g-1, a[2,"Sum Sq"], n-g, 1), b,
          effect("A:B", sum(scale(z, center=TRUE, scale=FALSE)^2)-sse, (g-1)*(k-1)))
}

adjust_family <- function(d, method) {
    m <- nrow(d)
    p <- d$p
    alpha <- 0.05
    tail <- switch(method, "bonferroni"=alpha/m, "sidak"=1-(1-alpha)^(1/m), alpha)
    if (method == "holm-sidak") {
        i <- order(p)
        adj <- cummax(-expm1(log1p(-p[i])*m:1))[order(i)]
    } else if (method == "sidak") {
        adj <- -expm1(log1p(-p)*m)
    } else {
        adj <- p.adjust(p, method=method)
    }
    width <- qt(1-tail/2, df=d$df)*d$se
    cbind(d, adjusted=adj, lower=d$estimate-width, upper=d$estimate+width, family_size=m)
}

reference <- function(cfg) {
    path <- function(name) file.path(cfg$case, name)
    d <- read.delim(path("input.tsv"), stringsAsFactors=FALSE)
    one <- cfg$compare == "B"
    if (one) d$A <- "B"
    # Explicitly align subject IDs even when visits are in different orders.
    y <- unclass(xtabs(value ~ subject + B, d))
    arm <- factor(d$A[match(rownames(y), d$subject)])
    gg <- cfg$correction == "gg"
    table <- omnibus(y, arm, gg)
    write_tsv(table, path("anova-reference.tsv"))
    between <- cfg$compare == "A-within-B"
    strata <- if (between) colnames(y) else levels(arm)
    labels <- if (between) levels(arm) else colnames(y)
    pairs <- if (cfg$control == "-") combn(labels, 2, simplify=FALSE) else
        lapply(setdiff(labels, cfg$control), function(label) c(label, cfg$control))
    if (!gg) {
        if (between) {
            model <- lm(value ~ A*B, d)
            df <- df.residual(model)
            ms <- deviance(model)/df
        } else {
            # Each subject has its own intercept, plus arm-specific visit effects.
            model <- if (one) lm(value ~ subject+B, d) else lm(value ~ subject+A:B, d)
            df <- df.residual(model)
            ms <- deviance(model)/df
        }
    }
    compare <- function(f, pair) {
        values <- function(label) if (between) y[arm == label, f] else y[arm == f, label]
        x <- values(pair[1])
        v <- values(pair[2])
        delta <- mean(x)-mean(v)
        if (gg) {
            fit <- t.test(x, v, paired=!between)
            se <- unname(fit$stderr)
            df <- unname(fit$parameter)
            t <- unname(fit$statistic)
            p <- fit$p.value
        } else {
            se <- sqrt(ms*(1/length(x)+1/length(v)))
            t <- delta/se
            p <- 2*pt(-abs(t), df)
        }
        data.frame(family=f, first=pair[1], second=pair[2], n_first=length(x),
                   n_second=length(v), estimate=delta, se=se, df=df, t=t, p=p)
    }
    families <- lapply(strata, function(f) do.call(rbind, lapply(pairs, function(pair) compare(f, pair))))
    if (cfg$family == "joint") families <- list(do.call(rbind, families))
    results <- do.call(rbind, lapply(families, adjust_family, method=cfg$adjust))
    write_tsv(results, path("pairs-reference.tsv"))
}

cases <- read.delim("cases.tsv", stringsAsFactors=FALSE)
for (i in seq_len(nrow(cases))) reference(cases[i, ])
