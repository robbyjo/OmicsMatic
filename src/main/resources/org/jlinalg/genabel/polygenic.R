# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
stopifnot(length(args) %% 2L == 0)
o <- as.list(setNames(args[seq(2,length(args),2)], args[seq(1,length(args),2)]))
if (!is.null(o[["r-library"]])) .libPaths(c(o[["r-library"]],.libPaths()))
if (!requireNamespace("GenABEL", quietly=TRUE) ||
    !identical(utils::packageDescription("GenABEL")[["Version"]],"1.8-0")) {
    cat("Install archived GenABEL 1.8-0 and GenABEL.data 1.0.0 with MASS, then select --rscript and --r-library.\n",file=stderr())
    quit(status=3)
}
suppressPackageStartupMessages(library(GenABEL))
options(digits=17)
tsv <- function(p) read.delim(p,header=TRUE,check.names=FALSE,colClasses="character",
                              quote="",comment.char="",na.strings=character(),strip.white=FALSE)
write_tsv <- function(d,p) {
    d[] <- lapply(d,function(x) {
        if (!is.numeric(x)) return(x)
        y <- sprintf("%.17g",x)
        y[is.na(x) & !is.nan(x)] <- NA_character_
        y
    })
    write.table(d,p,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
numeric_data <- function(x,name,missing=TRUE) {
    x[x %in% c("","NA",".")] <- NA_character_
    y <- suppressWarnings(as.numeric(x))
    if (any((!is.na(x) & !is.finite(y)) | (!missing & is.na(y)))) stop("Invalid numerical value in ",name)
    y
}
cols <- function(key) if(is.null(o[[key]])) character() else strsplit(o[[key]],",",fixed=TRUE)[[1]]
fit_model <- function() {
    ph <- tsv(o$phenotypes); k <- tsv(o$kinship)
    cs <- cols("covariates"); fs <- cols("factors");trait <- o$trait;vars <- c(trait,cs)
    if (names(ph)[1]!="id" || names(k)[1]!="id" || anyDuplicated(names(ph)) ||
        anyDuplicated(ph$id) || any(!nzchar(ph$id))) stop("Expected unique id rows and uniquely named phenotype columns")
    if (anyDuplicated(vars) || anyDuplicated(fs) || "id" %in% vars || any(!vars %in% names(ph)) ||
        any(make.names(vars)!=vars) || !all(fs %in% cs)) stop("Supply distinct, syntactically valid trait/covariate names; factors must be named covariates")
    ids <- ph$id; rows <- k[[1]]; cn <- names(k)[-1]
    if (nrow(k)!=length(cn) || anyDuplicated(rows) || anyDuplicated(cn) ||
        any(!nzchar(rows)) || !setequal(rows,cn) || !all(ids %in% rows))
        stop("Kinship must have unique matching row and column IDs covering the phenotypes")
    K <- matrix(NA_real_,nrow(k),length(cn),dimnames=list(rows,cn))
    if (o[["kinship-format"]]=="genabel-lower") {
        if (!identical(rows,cn)) stop("Packed GenABEL lower triangle requires columns in row-ID order")
        for(j in seq_along(cn)) {
            i <- seq(j,nrow(k)); K[i,j] <- numeric_data(k[[j+1L]][i],"kinship lower triangle",FALSE)
        }
        K[upper.tri(K)] <- t(K)[upper.tri(K)]
    } else {
        for(j in seq_along(cn)) K[,j] <- numeric_data(k[[j+1L]],"kinship",FALSE)
        K <- K[rows,rows,drop=FALSE]
        if (any(abs(K-t(K))>1e-10)) stop("Provide symmetric kinship or --kinship-format genabel-lower for the original IBS layout")
    }
    K <- K[ids,ids,drop=FALSE]
    ph <- ph[,c("id",vars),drop=FALSE]; rownames(ph) <- ids
    ph[[trait]] <- numeric_data(ph[[trait]],trait)
    for(n in cs) {
        x <- ph[[n]]; x[x %in% c("","NA",".")] <- NA_character_
        if (n %in% fs || any(!is.na(x) & is.na(suppressWarnings(as.numeric(x))))) ph[[n]] <- factor(x)
        else ph[[n]] <- numeric_data(x,n)
    }
    cc <- complete.cases(ph[,vars,drop=FALSE])
    if (sum(cc)<2L || length(unique(ph[[trait]][cc]))<2L) stop("Gaussian polygenic fitting requires variable outcomes on at least two complete samples")
    kept <- cs[vapply(cs,function(n) length(unique(ph[[n]][cc]))>1L,logical(1))]
    f <- if (length(cs)) reformulate(cs,response=trait) else ph[[trait]]
    if (is.null(o[["fix-h2"]])) {
        fit <- GenABEL::polygenic(f,kinship.matrix=K,data=ph,trait.type="gaussian",quiet=TRUE)
    } else {
        h <- as.numeric(o[["fix-h2"]])
        fit <- GenABEL::polygenic(f,kinship.matrix=K,data=ph,trait.type="gaussian",fixh2=h,quiet=TRUE)
    }
    stopifnot(inherits(fit,"polygenic"),length(fit$measuredIDs)==length(ids),
              identical(names(fit$residualY),ids),identical(names(fit$pgresidualY),ids),
              identical(names(fit$grresidualY),ids))
    saveRDS(fit,"polygenic.rds")
    measured <- fit$measuredIDs
    fixed_names <- if(length(kept)) colnames(model.matrix(reformulate(kept),
                    droplevels(ph[measured,,drop=FALSE]))) else "(Intercept)"
    par <- fit$h2an$estimate
    if (length(par)!=length(fixed_names)+(if(is.null(o[["fix-h2"]])) 2L else 1L))
        stop("Unexpected number of returned coefficients; inspect upstream.log")
    tv <- tail(par,1); h <- fit$esth2
    write_tsv(data.frame(id=ids,measured=measured,residualY=fit$residualY,
            pgresidualY=fit$pgresidualY,grresidualY=fit$grresidualY),"residuals.tsv")
    write_tsv(data.frame(term=fixed_names,estimate=as.vector(head(par,length(fixed_names)))),"fixed-effects.tsv")
    write_tsv(data.frame(n=sum(measured),h2=h,total_variance=tv,genetic_variance=tv*h,
            environmental_variance=tv*(1-h),minimum=fit$h2an$minimum),"fit.tsv")
    if (o[["write-inverse"]]=="true") {
        m <- fit$InvSigma
        write_tsv(data.frame(id=rownames(m),m,check.names=FALSE),"inverse.tsv")
    }
    if (any(!measured)) warning(sum(!measured)," samples were omitted by the original model. Their residuals remain missing.")
    if (!is.null(fit$h2an$code) && fit$h2an$code>2) warning("Original nlm optimizer termination code ",fit$h2an$code,". Inspect polygenic.rds and upstream.log.")
    if (identical(fit$convFGLS,FALSE)) warning("Original feasible GLS convergence check returned FALSE.")
    if (any(!is.finite(fit$grresidualY[measured]))) warning("Original GRAMMAR+ residuals include non-finite values on measured samples.")
    if (!is.null(o[["fix-h2"]]) && h %in% c(0,1)) warning("Fixed h2 is at an endpoint. The original eigen likelihood penalizes exact endpoints; inspect the returned coefficients and residuals.")
    write_tsv(data.frame(R=R.version.string,GenABEL=packageDescription("GenABEL")[["Version"]],
                         GenABEL.data=packageDescription("GenABEL.data")[["Version"]]),"runtime.tsv")
}
tryCatch(withCallingHandlers(fit_model(),warning=function(w) {
    cat("WARNING. ",gsub("[[:cntrl:]]+"," ",conditionMessage(w)),"\n",sep="",file=stderr())
    invokeRestart("muffleWarning")
}),error=function(e) {cat("GenABEL: ",conditionMessage(e),"\n",sep="",file=stderr());quit(status=2)})
