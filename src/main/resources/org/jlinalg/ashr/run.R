# SPDX-License-Identifier: GPL-3.0-or-later
# Each invocation fits the observations in one input table as a single ashr family.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) || length(args) %% 2L) stop("Incomplete ashr options")
opt <- as.list(setNames(args[seq(2, length(args), 2)], args[seq(1, length(args), 2)]))
notes <- character()
note <- function(text) notes <<- unique(c(notes, text))
fail <- function(text, code) {
    writeLines(text, "source-error.txt")
    if (length(notes)) writeLines(notes, "upstream-warnings.txt")
    message(text)
    quit(save = "no", status = code)
}
if (!requireNamespace("ashr", quietly = TRUE))
    fail("Install ashr 2.2-63 with its dependencies and select its library with --r-library", 3L)
version <- utils::packageDescription("ashr")$Version
if (package_version(version) != package_version("2.2-63"))
    fail(paste("Expected ashr 2.2-63. Found", version, "in", find.package("ashr")), 3L)

table_in <- function(path) {
    tab <- utils::read.delim(path, check.names = FALSE, colClasses = "character", quote = "",
                            na.strings = character(), comment.char = "", fill = FALSE, row.names = NULL)
    if (!nrow(tab) || any(!nzchar(names(tab))) || anyDuplicated(names(tab))) stop("Require data rows and unique named columns in ", path)
    tab
}
number <- function(x, field) {
    v <- suppressWarnings(as.numeric(x))
    bad <- is.na(v) & !(x %in% c("", "NA", "NaN"))
    if (any(bad)) stop("Invalid number in ", field, ": ", x[which(bad)[1]])
    v
}
scalar <- function(key, lower = -Inf, upper = Inf, closed = FALSE) {
    v <- number(opt[[key]], key)
    if (!is.finite(v) || if (closed) v < lower || v > upper else v <= lower || v >= upper)
        stop("Invalid --", key, ": ", opt[[key]])
    v
}
table_out <- function(tab, path) {
    for (col in names(tab)) if (is.numeric(tab[[col]])) tab[[col]] <- sprintf("%.17g", tab[[col]])
    utils::write.table(tab, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
read_prior <- function(path) {
    tab <- table_in(path)
    cols <- names(tab)
    if (!all(c("component","weight") %in% cols) || any(!nzchar(tab$component)) || anyDuplicated(tab$component))
        stop("Require unique component IDs and weights in --prior-file")
    w <- number(tab$weight, "weight")
    if (any(!is.finite(w)) || any(w < 0) || abs(sum(w) - 1) > 1e-8) stop("Prior weights must be nonnegative and sum to one")
    normal <- all(c("mean","sd") %in% cols)
    uniform <- all(c("a","b") %in% cols)
    if (xor("mean" %in% cols, "sd" %in% cols) || xor("a" %in% cols, "b" %in% cols))
        stop("Incomplete prior parameter columns")
    if (normal) {
        mu <- number(tab$mean, "prior mean")
        sd <- number(tab$sd, "prior sd")
        if (any(!is.finite(mu)) || any(!is.finite(sd)) || any(sd < 0)) stop("Invalid prior mean or sd")
    }
    if (uniform) {
        a <- number(tab$a, "prior a")
        b <- number(tab$b, "prior b")
        if (anyNA(a) || anyNA(b) || any(a > b)) stop("Invalid prior bounds a, b")
    }
    if (normal && uniform) return(ashr::tnormalmix(w, mu, sd, a, b))
    if (normal) return(ashr::normalmix(w, mu, sd))
    if (uniform && all(is.finite(a)) && all(is.finite(b))) return(ashr::unimix(w, a, b))
    stop("Require mean/sd for normal components, finite a/b for uniforms, or all four for truncated normals")
}
run <- function() {
    dat <- table_in(opt$input)
    if (!all(c("id","betahat","sebetahat") %in% names(dat))) stop("Require TSV columns id, betahat, sebetahat")
    if (any(!nzchar(dat$id)) || anyDuplicated(dat$id)) stop("Require a distinct nonempty id per row")
    x <- number(dat$betahat, "betahat")
    s <- number(dat$sebetahat, "sebetahat")
    if (any(s < 0, na.rm = TRUE)) stop("Standard errors must be nonnegative")
    excluded <- is.na(x) | is.na(s) | s == 0 | s == Inf
    if (any(excluded)) note(paste(sum(excluded), "row(s) have missing estimates/errors or zero/infinite SE. The original ashr exclusion rule omits these from mixture-weight estimation. Keep their returned rows when reviewing posterior values."))
    params <- list(betahat = x, sebetahat = s)
    choices <- list(mixcompdist=c("uniform","halfuniform","normal","+uniform","-uniform","halfnormal"),
                    method=c("fdr","shrink"), prior=c("nullbiased","uniform","unit"),
                    optmethod=c("mixSQP","cxxMixSquarem","mixEM","mixVBEM","w_mixEM"))
    for (key in names(choices)) if (!is.null(opt[[key]])) {
        if (!opt[[key]] %in% choices[[key]]) stop("Unknown --",key,". Choose ",paste(choices[[key]],collapse=", "))
        params[[key]] <- opt[[key]]
    }
    if (!is.null(opt$pointmass)) params$pointmass <- identical(opt$pointmass,"true")
    if (!is.null(opt$nullweight)) params$nullweight <- scalar("nullweight",0)
    if (!is.null(opt$gridmult)) params$gridmult <- scalar("gridmult",1)
    if (!is.null(opt$mode)) params$mode <- scalar("mode")
    if (!is.null(opt$df)) {
        df <- number(opt$df, "df")
        if (is.na(df) || df <= 0) stop("--df requires a positive number or Inf")
        params$df <- df
    }
    if (!is.null(opt$mixsd)) {
        grid <- number(strsplit(opt$mixsd, ",", fixed = TRUE)[[1]], "mixsd")
        if (!length(grid) || any(!is.finite(grid)) || any(grid <= 0)) stop("--mixsd requires comma-separated positive component scales; use --pointmass to add zero")
        params$mixsd <- grid
    }
    if (!is.null(opt[["prior-file"]])) {
        params$g <- read_prior(opt[["prior-file"]])
        params$fixg <- !identical(opt[["fix-g"]],"false")
        family <- if (inherits(params$g,"unimix")) "uniform" else if (inherits(params$g,"tnormalmix")) "halfnormal" else "normal"
        if (is.null(params$mixcompdist)) params$mixcompdist <- family
        compatible <- if (family == "uniform") c("uniform","halfuniform","+uniform","-uniform") else family
        if (!params$mixcompdist %in% compatible) stop("--mixcompdist disagrees with the supplied --prior-file component family")
    }
    ci_level <- if (!is.null(opt[["ci-level"]])) scalar("ci-level",0,1)
    ci_lfsr <- if (!is.null(opt[["ci-lfsr"]])) scalar("ci-lfsr",0,1,TRUE) else 1
    writeLines(c(paste("ashr",version), R.version.string, paste("mixsqp",utils::packageVersion("mixsqp"))),
               "runtime-versions.txt")
    fit <- do.call(ashr::ash,params)
    if (!inherits(fit,"ash") || !is.data.frame(fit$result) || nrow(fit$result) != nrow(dat)) stop("Wrong original posterior dimensions")
    dir.create("original",showWarnings = FALSE)
    saveRDS(fit,"original/fit.rds")
    result <- data.frame(id = dat$id,fit$result,check.names = FALSE)
    table_out(result,"results.tsv")
    g <- fit$fitted_g
    prior <- data.frame(component=seq_along(g$pi),weight=g$pi)
    for (col in c("mean","sd","a","b")) if (!is.null(g[[col]])) prior[[col]] <- g[[col]]
    table_out(prior,"prior.tsv")
    table_out(data.frame(loglik=ashr::get_loglik(fit),logLR=ashr::get_logLR(fit),observations=nrow(dat),
               excluded_from_weight_fit=sum(excluded),components=nrow(prior)), "fit-summary.tsv")
    if (identical(opt[["posterior-weights"]],"true")) {
        post <- t(ashr::comp_postprob(g,fit$data))
        if (!identical(dim(post),c(nrow(dat),nrow(prior)))) stop("Wrong original component posterior dimensions")
        colnames(post) <- paste0("component_",prior$component)
        table_out(data.frame(id=dat$id,post,check.names=FALSE), "posterior-weights.tsv")
    }
    if (!is.null(ci_level)) {
        ci <- ashr::ashci(fit,level=ci_level,lfsr_threshold=ci_lfsr,trace=FALSE)
        table_out(data.frame(id=dat$id,lower=ci[,1],upper=ci[,2]),"credible-intervals.tsv")
        if (any(!is.finite(ci))) note("Some original credible interval bounds are missing or nonfinite. Check --ci-lfsr and the input estimates and standard errors for the affected rows.")
    }
}
tryCatch(withCallingHandlers(run(),warning=function(w) {
    note(paste("Original ashr warning.",conditionMessage(w)))
}), error=function(e) fail(conditionMessage(e),2L))
if (length(notes)) writeLines(notes,"upstream-warnings.txt")
