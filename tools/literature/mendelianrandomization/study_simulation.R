# Isolate the authors' target-ancestry comparator, retaining their exact argument selections.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3)
.libPaths(c(args[2], .libPaths()))
root <- args[1]
out <- args[3]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(digits=17)

assignments <- function(expr, names) {
    if (!is.call(expr)) return(list())
    if (identical(expr[[1]], as.name("<-")) && as.character(expr[[2]])[1] %in% names)
        return(list(expr))
    unlist(lapply(as.list(expr)[-1], assignments, names=names), recursive=FALSE)
}
sources <- c("code202401200830.R", "code202401200830_SNP.R", "code202401200830_weak.R",
             "code_individual.R", "code20240227_0902.R", "code20240227_0902_neg.R",
             "code20240227_0902_weak.R")
result <- list()
for (i in seq_along(sources)) {
    name <- sources[i]
    expressions <- parse(file=file.path(root, name), encoding="UTF-8")
    env <- new.env(parent=globalenv())
    env$mvrnorm <- MASS::mvrnorm
    definitions <- c("DataGeneration", "DataGenerator_wald", "Comp_wald", "Wald_Ratio", "Comp")
    for (e in expressions) {
        if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% definitions)
            eval(e, env)
    }
    multi <- grepl("0902", name)
    individual <- grepl("individual", name)
    selected <- c(if (multi) c("betaX1G","betaY1G","sigma_b","sigma_b1","sigma_b2"), "obj","mr_ivw_re")
    calls <- assignments(body(env$Comp), selected)
    stopifnot(sum(vapply(calls, function(z) identical(z[[2]], as.name("obj")), logical(1))) == 1,
              sum(vapply(calls, function(z) identical(z[[2]], as.name("mr_ivw_re")), logical(1))) == 1)
    for (replicate in seq_len(if (individual) 1L else 32L)) {
        seed <- 1770000L + 100L * i + replicate
        set.seed(seed)
        # Choose values from the source simulation grids; generate independent, seeded draws.
        n <- if (grepl("_SNP",name)) 25L else 100L
        truth <- if (individual) .002 else if (replicate %% 2L) .05 else 0
        if (individual) {
            env$dataset <- env$Comp_wald(1000, 50000, n, .2, .3, truth, truth, 0, 0, .4, .01, .005)
        } else if (multi) {
            env$race <- 4
            rho <- if (grepl("_neg", name)) c(.1,.1,-.1,.1,-.1,-.1) else rep(.1,6)
            env$fdata <- env$DataGeneration(n, rep(truth,4), rho, 0, 0, 4)
        } else {
            env$dataset <- env$DataGeneration(n, truth, truth, .1, 0, 0)
        }
        for (expr in calls) eval(expr, env)
        obj <- env$obj
        fit <- env$mr_ivw_re
        x <- as.numeric(obj@betaX)
        y <- as.numeric(obj@betaY)
        sy <- as.numeric(obj@betaYse)
        sx <- as.numeric(obj@betaXse)
        w <- 1/sy^2
        beta <- sum(w*x*y) / sum(w*x*x)
        q <- sum(w*(y-beta*x)^2)
        se <- sqrt(max(1,q/(length(x)-1))/sum(w*x*x))
        p <- 2*pnorm(-abs(beta/se))
        observed <- c(fit@Estimate,fit@StdError,fit@Pvalue)
        expected <- c(beta,se,p)
        stopifnot(length(x)==n, max(abs(observed-expected)) < 1e-11)
        if (replicate == 1L) {
            tab <- data.frame(variant_id=paste0("sim",seq_along(x)), beta_exposure=x, se_exposure=sx,
                              beta_outcome=y, se_outcome=sy)
            write.table(tab, file.path(out,sub("[.]R$",".tsv",name)), sep="\t",quote=FALSE,row.names=FALSE)
        }
        result[[length(result)+1L]] <- data.frame(source=name,replicate,seed,n,truth,
            beta=observed[1],se=observed[2],p=observed[3],Q=fit@Heter.Stat[1],
            absolute_beta_difference=abs(beta-observed[1]),absolute_se_difference=abs(se-observed[2]),
            absolute_p_difference=abs(p-observed[3]))
    }
}
write.table(do.call(rbind,result),file.path(out,"simulations.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
cat("Verified", length(result), "separate comparator fits in MendelianRandomization",
    as.character(packageVersion("MendelianRandomization")), "on", R.version.string, "\n")
