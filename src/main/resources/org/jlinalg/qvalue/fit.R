# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
skip <- function(s) {message(s);quit(status=3L)}
if (!requireNamespace("jsonlite",quietly=TRUE)) skip("Install jsonlite in the selected R library.")
if (!requireNamespace("qvalue",quietly=TRUE)) skip("Install Bioconductor qvalue in the selected R library, or set --rscript.")
q <- jsonlite::fromJSON(args[1],simplifyVector=TRUE); dest <- args[2]
version <- utils::packageDescription("qvalue")[["Version"]]
if (!is.null(q[["expected-version"]]) && package_version(version)!=package_version(q[["expected-version"]]))
    skip(sprintf("Installed qvalue %s; select an Rscript with the requested qvalue %s.",version,q[["expected-version"]]))
op <- q$operation
function_name <- switch(op,estimate="qvalue",truncp="qvalue_truncp",pi0="pi0est",lfdr="lfdr",empirical="empPvals")
if(!function_name %in% getNamespaceExports("qvalue"))
    skip(sprintf("This qvalue %s installation does not export %s. Select an Rscript providing the requested function; the upstream StoreyLab source provides qvalue_truncp.",version,function_name))
options(digits=17)
warn <- character()
record <- function(w) warn <<- unique(c(warn,w))
read_tsv <- function(path) {
    con <- if(endsWith(tolower(path),".gz")) gzfile(path,"rt",encoding="UTF-8") else file(path,"rt",encoding="UTF-8")
    on.exit(close(con))
    # Treat the header as a record while checking width. read.table(header=TRUE) silently
    # consumes the first data field as row names when a malformed header is one field short.
    x <- withCallingHandlers(read.delim(con,header=FALSE,colClasses="character",na.strings=character(),
               row.names=NULL,fill=FALSE,check.names=FALSE,quote='"',comment.char="",blank.lines.skip=FALSE),
        warning=function(w) {if(grepl("invalid input|embedded nul|EOF within quoted",conditionMessage(w),ignore.case=TRUE))
            stop("Re-export a complete UTF-8 TSV with balanced double quotes.",call.=FALSE)})
    header <- as.character(x[1,,drop=TRUE])
    if(nrow(x)<2L || !ncol(x) || anyDuplicated(header) || any(!nzchar(header)))
        stop("Supply a nonempty TSV with unique named columns.",call.=FALSE)
    names(x) <- header
    x[-1L,,drop=FALSE]
}
column <- function(x,field) {
    if(!field %in% names(x)) stop(sprintf("Column '%s' is missing. Check the header and the selected field.",field),call.=FALSE)
    x[[field]]
}
number <- function(x,missing_ok,field) {
    absent <- trimws(x) %in% c("","NA","NaN",".");v <- suppressWarnings(as.numeric(x));v[absent] <- NA_real_
    if(any(!absent & !is.finite(v)) || (!missing_ok && any(absent)))
        stop(sprintf("Provide finite numeric values in %s%s.",field,if(missing_ok) " or NA for a missing P" else ""),call.=FALSE)
    v
}
emit <- function(name,tab) {
    for(k in names(tab)) if(is.double(tab[[k]])) {
        v <- tab[[k]]; text <- sprintf("%.17g",v)
        text[is.na(v) & !is.nan(v)] <- NA_character_;tab[[k]] <- text
    }
    write.table(tab,file.path(dest,name),sep="\t",row.names=FALSE,quote=TRUE,qmethod="double",na="NA",fileEncoding="UTF-8")
}
arg <- function(key,default) if(is.null(q[[key]])) default else q[[key]]
upstream_args <- function(keys) {
    values <- q[intersect(names(keys),names(q))];names(values) <- unname(keys[names(values)]);values
}
model <- function() {
    data <- read_tsv(q$input);n <- nrow(data);rows <- seq_len(n)
    field <- q[["id-column"]]
    id <- if(is.null(field)) {if(op=="empirical") rep("",n) else as.character(rows)} else column(data,field)
    out <- list(operation=op,function_name=function_name,qvalue_version=version,r_version=R.version.string,input_sha256=q$input_sha256,rows=n)
    if(op=="empirical") {
        f <- arg("stat-column","stat");stat <- number(column(data,f),FALSE,f);null <- read_tsv(q$null_file)
        m <- as.matrix(as.data.frame(lapply(null,number,missing_ok=FALSE,field="null matrix"),check.names=FALSE))
        pooled <- arg("pool",TRUE)
        if(!pooled && nrow(m)!=n && ncol(m)!=n)
            stop("For --pool false provide a null matrix with one dimension equal to the observed-statistic count.",call.=FALSE)
        p <- qvalue::empPvals(stat=stat,stat0=m,pool=pooled)
        if(length(p)!=n) stop("Unexpected original empirical P-value length.")
        emit("empirical.tsv",data.frame(row=rows,id=id,stat=stat,p=p))
        out$null_sha256 <- q$null_sha256;out$null_columns <- ncol(m);out$null_rows <- nrow(m)
        out$pool <- pooled;out$n_used <- n
    } else {
        f <- arg("p-column","p");p <- number(column(data,f),TRUE,f);valid <- !is.na(p)
        if(!any(valid) || any(p[valid]<0 | p[valid]>1)) stop("Provide at least one observed P and use values in [0,1].",call.=FALSE)
        if(any(!valid)) record(sprintf("Excluded %d missing P values from estimation; source row indices are preserved.",sum(!valid)))
        pi_options <- upstream_args(c(lambda="lambda","pi0-method"="pi0.method","smooth-df"="smooth.df","smooth-log"="smooth.log.pi0"))
        density <- upstream_args(c(trunc="trunc",monotone="monotone",transf="transf",adj="adj",eps="eps"))
        opts <- upstream_args(c("pi0"="pi0","fdr-level"="fdr.level","lfdr-out"="lfdr.out",pfdr="pfdr"))
        if(op %in% c("estimate","truncp")) {
            fit <- do.call(getExportedValue("qvalue",function_name),c(list(p=p),opts,pi_options,density))
            if(!identical(as.numeric(fit$pvalues),p)) stop("Original P-value axis differs from its input.")
            lf <- fit$lfdr;qs <- fit$qvalues;sig <- rep(NA,n)
            # Historical qvalue returns 'significant' on the compressed nonmissing observations.
            if(!is.null(fit$significant)) {
                if(length(fit$significant)!=sum(valid)) stop("Unexpected significance axis from the original qvalue fit.")
                sig[valid] <- fit$significant
            }
        } else {
            fit <- if(is.null(q[["pi0"]])) do.call(qvalue::pi0est,c(list(p=p),pi_options)) else list(pi0=q[["pi0"]])
            if(op=="lfdr") lf <- do.call(qvalue::lfdr,c(list(p=p,pi0=fit$pi0),density))
            qs <- sig <- rep(NA,n)
        }
        if(op!="pi0") {
            if(is.null(lf)) lf <- rep(NA_real_,n)
            if(length(qs)!=n || length(lf)!=n) stop("Original per-test output does not align with input rows.")
            emit("rows.tsv",data.frame(row=rows,id=id,p=p,qvalue=qs,lfdr=lf,significant=sig))
            if(any(!is.finite(qs[valid])) && op!="lfdr") record("Original q-values include undefined values on observed P values; inspect pFDR at exact zero.")
            if(any(!is.finite(lf[valid])) && !identical(q[["lfdr-out"]],FALSE)) record("Original local FDR includes undefined values on observed P values.")
        }
        emit("pi0.tsv",data.frame(pi0=fit$pi0,pi1=1-fit$pi0,n=sum(valid)))
        lambda <- fit$lambda;if(is.null(lambda)) lambda <- numeric()
        smooth <- fit$pi0.smooth;if(is.null(smooth)) smooth <- rep(NA_real_,length(lambda))
        est <- fit$pi0.lambda;if(is.null(est)) est <- numeric()
        emit("lambda.tsv",data.frame(lambda=lambda,pi0_lambda=est,pi0_smooth=smooth))
        out$n_used <- sum(valid);out$lambda_rows <- length(lambda);out$pi0 <- fit$pi0
        if(op=="truncp") out$max_observed_p <- max(p[valid])
    }
    out$settings <- q[setdiff(names(q),c("input","input_sha256","null_file","null_sha256","operation"))]
    out$warnings <- as.list(warn)
    jsonlite::write_json(out,file.path(dest,"runtime.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA,na="null")
}
tryCatch(withCallingHandlers(model(),warning=function(w){record(conditionMessage(w));invokeRestart("muffleWarning")}),
         error=function(e){message(conditionMessage(e));quit(status=2L)})
