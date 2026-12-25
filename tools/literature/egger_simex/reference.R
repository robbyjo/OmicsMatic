# SPDX-License-Identifier: GPL-3.0-or-later
# Generate controls with the actual R package. Invoked by check.py in a fresh directory.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, packageVersion("simex") == "1.8")
library(simex)
options(digits=17, warn=1)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
# Only evaluate the pinned TwoSampleMR Isq definition, without loading a full analysis stack.
code <- parse(args[1])
isq <- Filter(function(z) is.call(z) && identical(z[[1]], as.name("<-")) &&
                 identical(z[[2]], as.name("Isq")), as.list(code))
stopifnot(length(isq) == 1)
eval(isq[[1]])
dataenv <- new.env()
load(args[2], envir=dataenv)
d <- subset(dataenv$dodata, ldlcp2 < 1e-8)
stopifnot(nrow(d) == 73)
write <- function(x, file) write.table(x, file, sep="\t", quote=FALSE, row.names=FALSE, na="NA")

control <- function(name, bx, sx, by, sy, seed=1L, B=100L, lambda=c(.5,1,1.5,2),
                    fit="quadratic", variance="quadratic", policy="always",
                    metric="gx", ids=paste0("v", seq_along(bx)), alpha=.05) {
    folder <- file.path(args[3], name)
    stopifnot(dir.create(folder))
    file <- function(k) file.path(folder, paste0(k, ".tsv"))
    input <- data.frame(variant_id=ids, beta_exposure=bx, se_exposure=sx,
                        beta_outcome=by, se_outcome=sy)
    write(input, file("input"))
    v <- read.delim(file("input"))
    x <- abs(v$beta_exposure)
    y <- v$beta_outcome * ifelse(v$beta_exposure < 0, -1, 1)
    sx <- v$se_exposure
    sy <- v$se_outcome
    n <- length(x)
    q <- function(b, s) sum((b - weighted.mean(b, 1/s^2))^2/s^2)
    gx <- Isq(x, sx)
    weighted <- Isq(x/sy, sx/sy)
    value <- if (metric == "gx") gx else weighted
    decision <- if (policy == "always") "SIMEX" else if (value < 0.6) "SUPPRESS" else if (value > .8) "NAIVE" else "SIMEX"
    write(data.frame(n, q_gx=q(x,sx), i2_gx=gx, q_weighted=q(x/sy,sx/sy),
                     i2_weighted=weighted, decision, weak_f_below_10=sum((x/sx)^2 < 10)), file("diagnostics"))
    write(data.frame(seed, B, lambda=paste(lambda, collapse=","), fit, variance, policy, metric, alpha), file("settings"))
    if (decision == "SUPPRESS") return(invisible(NULL))
    mod <- lm(y ~ x, data=data.frame(x, y), weights=1/sy^2, x=TRUE)
    # simex invokes update.lm outside this function. Embed the original weight vector.
    mod$call$weights <- unname(mod$weights)
    if (name == "ldl") {
        stopifnot(abs(coef(mod)[2] - 0.617313145802249) < 1e-10,
                  abs(weighted - 0.979156178540543) < 1e-10)
    }
    if (decision == "SIMEX") {
        set.seed(seed)
        ref <- simex(mod, SIMEXvariable="x", measurement.error=sx, lambda=lambda, B=B,
                     fitting.method=fit, jackknife.estimation=variance, asymptotic=FALSE)
        theta <- as.matrix(ref$SIMEX.estimates)
        vc <- as.matrix(ref$variance.jackknife.lambda)
        stopifnot(all(theta[,1] == c(-1, 0, lambda)), all(vc[,1] == theta[,1]))
        V <- ref$variance.jackknife
        terms <- summary(ref)$coefficients$jackknife
        path <- data.frame(lambda=theta[-1,1], intercept=theta[-1,2], slope=theta[-1,3],
                           intercept_variance=vc[-1,2], covariance=vc[-1,3], slope_variance=vc[-1,5])
    } else {
        s <- summary(mod)
        V <- s$cov.unscaled * max(1, s$sigma)^2
        b <- coef(mod)
        se <- sqrt(diag(V))
        terms <- cbind(b, se, b/se, 2 * pt(-abs(b/se), n - 2))
        path <- data.frame(lambda=0, intercept=b[1], slope=b[2], intercept_variance=V[1,1],
                           covariance=V[1,2], slope_variance=V[2,2])
    }
    width <- qt(1-alpha/2, n-2) * terms[,2]
    write(path, file("path"))
    write(data.frame(term=c("intercept","slope"), estimate=terms[,1], variance=diag(V),
                     se=terms[,2], df=n-2, t=terms[,3], p_value=terms[,4],
                     lower=terms[,1]-width, upper=terms[,1]+width, covariance=V[1,2],
                     method=decision), file("results"))
    cat(name, decision, terms[2,1], terms[2,2], "\n")
}
control("ldl", d$ldlcbeta, d$ldlcse, d$chdbeta, d$chdse, ids=d$rsid, seed=731L, B=1000L)
bx <- c(.06, -.1, 0, .095, .18, -.04, .07, -.11)
sx <- c(.018,.024,.021,.013,.016,.031,.012,.031)
by <- c(-.03,.018,.02,.13,.19,.071,.12,-.01)
sy <- c(.017,.04,.05,.047,.013,.015,.026,.025)
control("unequal", bx,sx,by,sy)
control("mixed", bx,sx,by,sy, seed=-43L, B=81L, lambda=c(1.5,.25,1,.75), fit="linear", alpha=.1)
control("linear", bx,sx,by,sy, seed=0L, B=53L, lambda=c(.35,1.6), fit="linear", variance="linear")
control("variance", bx,sx,by,sy, seed=219L, B=40L, variance="linear")
control("unstable", bx, sx, bx * .5 + .0001 * by, sy, seed=1L, B=3L)
for (i in 1:4) {
    x <- c(8-i,7,8,9,8+i)
    y <- 1+2*x+c(8,-8,0,-8,8)
    control(paste0("threshold",i), x,1,y,1,policy="p125")
}
control("weighted", x,1,y,c(4,7,8,9,11),policy="p125",metric="weighted")
control("floor", x,1,x+.001*y,1,policy="p125",metric="weighted")
