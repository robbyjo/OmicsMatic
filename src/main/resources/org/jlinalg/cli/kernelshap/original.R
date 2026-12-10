# SPDX-License-Identifier: GPL-3.0-or-later
# Accept only explicit tables or a trusted, locally supplied model object.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 18L)
lib <- args[1]; model_path <- args[2]; rds <- args[3] == "rds"
data_path <- args[4]; background_path <- args[5]; weights_path <- args[6]
link <- args[7]; predict_type <- args[8]; lambda <- args[9]; model_pkg <- args[10]
method <- args[11]; degree <- args[12]; m <- args[13]; tol <- args[14]
max_iter <- args[15]; seed <- args[16]; out <- args[17]; version <- args[18]
options(digits = 17, warn = 1)
skip <- function(msg) { cat("SKIP3.", msg, "\n", file = stderr()); quit(status = 3L) }
if (nzchar(lib)) .libPaths(c(lib, .libPaths()))
if (!requireNamespace("kernelshap", quietly = TRUE) ||
    as.character(utils::packageVersion("kernelshap")) != version)
  skip(paste("Install kernelshap", version, "and its dependencies in the selected R library."))
if (nzchar(model_pkg) && !requireNamespace(model_pkg, quietly = TRUE))
  skip(paste("Install the fitted model's R package", model_pkg, "in the selected library."))

read_table <- function(path, id_header) {
  tab <- utils::read.delim(path, check.names = FALSE, colClasses = "character",
                          stringsAsFactors = FALSE, na.strings = character(), quote = "",
                          comment.char = "", fill = FALSE, row.names = NULL)
  if (ncol(tab) < 2L || !nrow(tab) || names(tab)[1] != id_header ||
      any(!nzchar(names(tab))) || anyDuplicated(names(tab)) ||
      any(!nzchar(tab[[1]])) || anyDuplicated(tab[[1]]))
    stop("Require a nonempty TSV with unique column names and unique ", id_header, " IDs: ", basename(path))
  ids <- tab[[1]]; tab <- tab[-1]
  for (j in seq_along(tab)) {
    tab[[j]] <- suppressWarnings(as.numeric(tab[[j]]))
    if (any(!is.finite(tab[[j]]))) stop("Nonfinite/missing input in column ", names(tab)[j], " of ", basename(path))
  }
  rownames(tab) <- ids
  tab
}

table_out <- function(tab, name) {
  utils::write.table(tab, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

X <- read_table(data_path, "sample")
bg <- read_table(background_path, "sample")
features <- names(X); n <- nrow(X); p <- ncol(X)
if (!setequal(features, names(bg))) stop("Data and background must have identical feature sets")
bg <- bg[, features, drop = FALSE]
w <- NULL
if (nzchar(weights_path)) {
  wt <- read_table(weights_path, "sample")
  if (!identical(names(wt), "weight") || !setequal(rownames(wt), rownames(bg)))
    stop("Weights require one row per background sample and the column weight")
  w <- wt[rownames(bg), "weight"]
  if (any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0)
    stop("Provide finite nonnegative background weights with a finite positive sum")
}

if (rds) {
  model <- readRDS(model_path)
  if (inherits(model, "cv.glmnet")) {
    if (!requireNamespace("glmnet", quietly = TRUE)) skip("Install glmnet to predict from the trusted cv.glmnet object")
    if (!nzchar(predict_type)) predict_type <- "link"
    if (!nzchar(lambda)) lambda <- "lambda.min"
    fitted_features <- rownames(stats::coef(model, s = lambda))
    if (!is.null(fitted_features)) {
      fitted_features <- setdiff(fitted_features,"(Intercept)")
      if (!setequal(fitted_features,features)) stop("The fitted cv.glmnet feature names differ from the input columns")
    } else {
      stop("This cv.glmnet coefficient layout lacks a single labeled feature axis; use exported numeric coefficients")
    }
    predictor <- function(object, newdata)
      stats::predict(object, newx = as.matrix(newdata[, fitted_features, drop=FALSE]), s = lambda, type = predict_type)
  } else {
    if (nzchar(lambda)) stop("--lambda requires a fitted cv.glmnet model")
    predictor <- function(object, newdata) {
      a <- list(object=object,newdata=newdata)
      if (nzchar(predict_type)) a$type <- predict_type
      do.call(stats::predict, a)
    }
  }
} else {
  coef <- read_table(model_path, "feature")
  if ("(Intercept)" %in% features || !setequal(rownames(coef), c("(Intercept)", features)))
    stop("The model requires (Intercept) and exactly one row for each data feature")
  model <- list(beta=as.matrix(coef[features,,drop=FALSE]), intercept=as.numeric(coef["(Intercept)",,drop=TRUE]))
  predictor <- function(object, newdata) {
    eta <- sweep(as.matrix(newdata) %*% object$beta, 2L, object$intercept, "+")
    if (link == "logit") stats::plogis(eta) else eta
  }
}

output_names <- NULL
checked_prediction <- function(object, newdata) {
  z <- predictor(object, newdata)
  if (is.vector(z) && is.numeric(z) || is.numeric(z) && is.null(dim(z))) z <- matrix(z, ncol=1L)
  z <- as.matrix(z)
  if (!is.numeric(z) || length(dim(z)) != 2L || nrow(z) != nrow(newdata) || !ncol(z) || any(!is.finite(z)))
    stop("Prediction method must return one finite numeric vector or matrix row per input sample")
  nm <- colnames(z)
  if (is.null(nm)) nm <- if (ncol(z)==1L) "prediction" else paste0("output",seq_len(ncol(z)))
  if (anyNA(nm) || any(!nzchar(nm)) || anyDuplicated(nm) || any(grepl("[\t\r\n]",nm)))
    stop("Model output columns require distinct, nonempty names without delimiters")
  if (is.null(output_names)) output_names <<- nm
  if (!identical(nm,output_names)) stop("Prediction output names or order changed during evaluation")
  colnames(z) <- nm
  z
}

exact <- method=="exact" || method=="auto" && p<=8L
d <- if (method=="sampling") 0L else if (nzchar(degree)) as.integer(degree) else 1L + as.integer(p %in% 4:16)
if (!exact && p>1L && d>p%/%2L) stop("hybrid-degree exceeds floor(feature count / 2)")
if (exact && p >= 31L) stop("Enumeration exceeds R matrix dimensions. Use --method hybrid or auto")
params <- list(object=model, X=X, bg_X=bg, bg_w=w, pred_fun=checked_prediction,
               exact=exact, hybrid_degree=d, parallel=FALSE, verbose=TRUE,
               tol=as.numeric(tol), max_iter=as.integer(max_iter))
if (nzchar(m)) params$m <- as.integer(m)
if (nzchar(seed)) params$seed <- as.integer(seed)
# Use the exported function. Explicit pred_fun and data inputs apply to the selected model method.
fit <- do.call(kernelshap::kernelshap, params)
k <- length(output_names)
S <- if (is.matrix(fit$S)) list(fit$S) else fit$S
se <- if (is.null(fit$SE)) NULL else if (is.matrix(fit$SE)) list(fit$SE) else fit$SE
pred <- as.matrix(fit$predictions)
if (length(S)!=k || length(fit$baseline)!=k || !identical(dim(pred),c(n,k)))
  stop("Unexpected output dimensions from the original package")
long <- vector("list",k); forecasts <- vector("list",k)
for (i in seq_len(k)) {
  if (!identical(dim(S[[i]]),c(n,p)) || any(!is.finite(S[[i]]))) stop("Nonfinite or incomplete original attribution matrix")
  if (!is.null(se) && !identical(dim(se[[i]]),c(n,p))) stop("Unexpected original standard error dimensions")
  long[[i]] <- data.frame(sample=rep(rownames(X),each=p),output=output_names[i],
                          feature=rep(features,n),shap=as.vector(t(S[[i]])),
                          se=if (is.null(se)) NA_real_ else as.vector(t(se[[i]])))
  forecasts[[i]] <- data.frame(sample=rownames(X),output=output_names[i],prediction=pred[,i],baseline=fit$baseline[i])
}
table_out(do.call(rbind,long),"shap.tsv")
table_out(do.call(rbind,forecasts),"predictions.tsv")
its <- if (is.null(fit$n_iter)) rep(0L,n) else fit$n_iter
conv <- if (is.null(fit$converged)) rep(TRUE,n) else fit$converged
table_out(data.frame(sample=rownames(X),iterations=its,converged=tolower(conv)),"diagnostics.tsv")
table_out(data.frame(key=c("R","kernelshap","model_class","model_package","predict_type","lambda","exact",
                           "hybrid_degree","m_exact","prop_exact","sampled_per_iteration","features","samples",
                           "background_rows","outputs","nonconverged_rows"),
                     value=c(R.version.string,version,paste(class(model),collapse=","),
                             if(inherits(model,"cv.glmnet"))paste0("glmnet ",utils::packageVersion("glmnet")) else model_pkg,
                             predict_type,lambda,fit$exact,d,fit$m_exact,fit$prop_exact,
                             if(is.null(fit$m)) 0L else fit$m,p,n,nrow(bg),k,sum(!conv))),"settings.tsv")
if (any(!conv)) writeLines(paste(sum(!conv), "sample(s) reached max-iter before the original convergence criterion. Inspect diagnostics.tsv and standard errors, then increase --max-iter or --m."),file.path(out,"source-warnings.txt"))
