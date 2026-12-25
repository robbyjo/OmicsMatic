#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run after study.py verifies the six upstream files. Never source the plotting scripts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Run study.py with an output directory and Rscript.")
root <- normalizePath(args[[1]], mustWork = TRUE)
options(digits = 17L, OutDec = ".", contrasts = c("contr.treatment", "contr.poly"), warn = 1L)
set.seed(155L)  # randomized quantile residuals are unused

write_tsv <- function(name, x) {
    path <- file.path(root, paste0(name, ".tsv"))
    stopifnot(!file.exists(path), is.data.frame(x))
    for (k in names(x)) {
        v <- x[[k]]
        if (is.double(v)) {
            stopifnot(!any(is.nan(v) | is.infinite(v)))
            x[[k]] <- sprintf("%.17g", v)
        }
        stopifnot(!any(grepl("[\r\n\t]", as.character(x[[k]]))))
    }
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

notes <- data.frame(stage = character(), warning = character())
checked <- function(stage, expr) {
    withCallingHandlers(expr, warning = function(w) {
        text <- trimws(gsub("[\r\n\t]+", " ", conditionMessage(w)))
        notes <<- rbind(notes, data.frame(stage = stage, warning = text))
    })
}
packages <- c("gamlss", "gamlss.dist", "gamlss.data", "gamlss.cens", "survival")
absent <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(absent)) {
    message("SKIP3. Install or repair ", paste(absent, collapse = ", "),
            " and their dependencies for this Rscript. Rerun study.py in a new directory.")
    quit(status = 3L)
}
checked("libraries", {
    library(gamlss)
    library(gamlss.cens)
    library(survival)
    gen.cens(LOGNO, type = "right")
})
write_tsv("versions", data.frame(package = c("R", packages),
    version = c(as.character(getRversion()), vapply(packages, function(p)
        packageDescription(p, fields = "Version"), character(1)))))

read_figure <- function(name, n, groups) {
    e <- new.env(parent = emptyenv())
    load(file.path(root, "data", paste0(name, ".rdata")), envir = e)
    d <- e[[name]]
    stopifnot(is.data.frame(d), nrow(d) == n, length(d$id) == n, !anyDuplicated(d$id),
              !anyNA(d), all(d$n.day > 0), identical(levels(d$group), groups),
              identical(as.character(e$id.group$id), groups), e$n.group == length(groups))
    if (!all(as.integer(table(d$group)) == e$id.group$n))
        warning(name, " group sizes in id.group differ from the table. Using observed rows.")
    d
}
groups <- c("Cas9", "Cas9 + FOXA1", "HNF4G-KO", "HNF4G-KO + FOXA1")
Fig4b <- checked("Fig4b", read_figure("Fig4b", 40L, groups))
Fig4c <- checked("Fig4c", read_figure("Fig4c", 40L, groups))
Fig2e <- checked("Fig2e", read_figure("Fig2e", 26L, c("Cas-9 control", "HNF4g KO")))
y <- Fig4c$n.day_surv
stopifnot(all(Fig4b$n.met >= 0 & Fig4b$n.met == floor(Fig4b$n.met)),
          is.Surv(y), attr(y, "type") == "right", all(y[, 1] > 0), all(y[, 2] %in% 0:1))
write_tsv("Fig4b", data.frame(id = Fig4b$id, group = Fig4b$group, days = Fig4b$n.day,
                               count = Fig4b$n.met))
# Four times in the supplied survival object differ from n.day.
write_tsv("Fig4c", data.frame(id = Fig4c$id, group = Fig4c$group, time = y[, 1], event = y[, 2]))
write_tsv("Fig2e", data.frame(id = Fig2e$id, group = Fig2e$group, time = Fig2e$n.day, event = 1L))

# Fig4c uses survfit for the plotted curves. Fig2e uses Surv(time) with every row an event.
km <- survfit(n.day_surv ~ group, data = Fig4c)
stopifnot(identical(names(km$strata), paste0("group=", groups)))
write_tsv("km", data.frame(stratum = rep(groups, km$strata), time = km$time,
                           n_risk = km$n.risk, n_event = km$n.event, n_censor = km$n.censor,
                           survival = km$surv))
lr <- survdiff(Surv(n.day) ~ group, data = Fig2e)
df <- length(lr$n) - 1L
write_tsv("logrank", data.frame(chisq = lr$chisq, df = df,
                                p_value = pchisq(lr$chisq, df, lower.tail = FALSE)))

# Fit each reference anew, preserving the order of all non-reference groups.
# PO is a sensitivity check for the caption. The Fig4b script itself uses NBI.
fits <- estimates <- predictions <- NULL
for (model in c("nbi", "logno-rc", "poisson")) {
    for (ref in groups) {
        data <- if (model == "logno-rc") Fig4c else Fig4b
        data$group <- factor(as.character(data$group), levels = c(ref, groups[groups != ref]))
        stage <- paste(model, ref)
        checked(stage, {
            fit <- switch(model,
                nbi = gamlss(n.met ~ group + log(n.day), data = data, family = NBI),
                "logno-rc" = gamlss(n.day_surv ~ group, sigma.formula = ~group,
                                    data = data, family = LOGNOrc),
                poisson = gamlss(n.met ~ group + log(n.day), data = data, family = PO))
            invisible(capture.output(s <- summary(fit, save = TRUE)))
            if (!isTRUE(fit$converged)) stop(stage, " did not converge.")
            if (model == "nbi" && all(fit$sigma.fv < 1e-4))
                warning("NBI reached the Poisson density threshold. The exported raw dispersion ",
                        "statistics are numerical artifacts and cannot support inference.")
        })
        tab <- s$coef.table
        nm <- length(fit$mu.coefficients)
        ns <- length(fit$sigma.coefficients)
        n <- nrow(data)
        stopifnot(nobs(fit) == n, nrow(tab) == nm + ns, ncol(tab) == 4L,
                  all(is.finite(tab)), nm + ns == fit$df.fit)
        # Store raw summary columns, including the QR fallback on the NBI boundary.
        # Its mu test uses n - mu.df, whereas the model residual df counts sigma too.
        estimates <- rbind(estimates, data.frame(model = model, reference = ref,
            parameter = rep(c("mu", "sigma"), c(nm, ns)), index = c(seq_len(nm), seq_len(ns)),
            estimate = tab[, 1], std_error = tab[, 2], statistic = tab[, 3],
            p_value = tab[, 4], row.names = NULL))
        fits <- rbind(fits, data.frame(model = model, reference = ref, n = n,
            df = fit$df.residual, deviance = fit$G.deviance, aic = fit$aic, bic = fit$sbc,
            iterations = fit$iter, converged = fit$converged))
        predictions <- rbind(predictions, data.frame(model = model, reference = ref,
            index = seq_len(n), mu = as.numeric(fit$mu.fv),
            sigma = if (ns > 0L) as.numeric(fit$sigma.fv) else NA_real_))
    }
}
write_tsv("estimates", estimates)
write_tsv("fits", fits)
write_tsv("fitted", predictions)
write_tsv("warnings", notes)
