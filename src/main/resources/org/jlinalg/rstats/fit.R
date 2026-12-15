# SPDX-License-Identifier: GPL-3.0-or-later
argv <- commandArgs(trailingOnly=TRUE)
skip <- function(s) { message(s); quit(status=3L) }
if (!requireNamespace("jsonlite", quietly=TRUE)) skip("Install jsonlite for the selected Rscript and retry.")
q <- jsonlite::fromJSON(argv[1], simplifyVector=TRUE)
out <- argv[2]
version <- as.character(utils::packageVersion("stats"))
if (!is.null(q$expected_version) && version != q$expected_version)
    skip(sprintf("Installed stats %s; select an Rscript providing requested stats %s.", version, q$expected_version))
options(digits=17, contrasts=c("contr.treatment","contr.poly"))
notices <- character()
notice <- function(s) notices <<- unique(c(notices,s))
data <- withCallingHandlers(utils::read.delim(q$input, header=TRUE, sep="\t", quote="\"",
    comment.char="", colClasses="character", check.names=FALSE, na.strings=NULL, row.names=NULL,
    stringsAsFactors=FALSE, fill=FALSE, fileEncoding="UTF-8"),warning=function(w) stop(conditionMessage(w)))
if (!nrow(data) || any(!nzchar(names(data))) || anyDuplicated(names(data))) stop("Supply a nonempty TSV with distinct, nonblank column names.")
needed <- function(x) { absent <- setdiff(x,names(data)); if(length(absent)) stop("Missing input column: ",paste(absent,collapse=", ")) }
num <- function(x,label, allow_na=FALSE) {
    miss <- is.na(x) | x %in% c("","NA")
    v <- suppressWarnings(as.numeric(x))
    if (any(!miss & !is.finite(v)) || (!allow_na && any(miss))) stop("Expected finite numeric values in ",label)
    v[miss] <- NA_real_
    v
}
save_table <- function(x,name) utils::write.table(x,file.path(out,name),sep="\t",row.names=FALSE,
    col.names=TRUE,quote=which(vapply(x,is.character,logical(1))),qmethod="double",na="NA",fileEncoding="UTF-8")
info <- list(operation=q$operation,input_sha256=q$input_sha256,input_rows=nrow(data),
             stats_version=version,r_version=as.character(getRversion()))

regression <- function() {
    xs <- as.character(q$covariates); factors <- as.character(q$factors)
    needed(c(q$response,xs,q$weights,q$trials))
    y <- num(data[[q$response]],q$response,TRUE)
    cases <- data.frame(.response=y)
    w <- if (is.null(q$weights)) rep(1,length(y)) else num(data[[q$weights]],q$weights,TRUE)
    if(any(w<0,na.rm=TRUE)) stop("Regression weights must be nonnegative.")
    tr <- if (is.null(q$trials)) NULL else num(data[[q$trials]],q$trials,TRUE)
    if (!is.null(tr) && (any(tr<1 | tr!=floor(tr),na.rm=TRUE) || any(y<0 | y!=floor(y) | y>tr,na.rm=TRUE)))
        stop("Grouped binomial input requires positive integer trials and successes between zero and trials.")
    if (q$family!="gaussian" && is.null(tr) && any(y<0 | y>1,na.rm=TRUE)) stop("Binomial response must lie between zero and one.")
    internal <- if(length(xs)) paste0(".v",seq_along(xs)) else character()
    for (i in seq_along(xs)) {
        v <- data[[xs[i]]]
        if(xs[i] %in% factors) {v[!nzchar(v)] <- NA_character_;v <- factor(v)}
        else v <- num(v,xs[i],TRUE)
        cases[[internal[i]]] <- v
    }
    complete <- stats::complete.cases(cases) & !is.na(w)
    if(!is.null(tr)) complete <- complete & !is.na(tr)
    if(any(!complete) && q$na_action=="fail") stop("Missing selected response, covariate, trial or weight; supply complete input or choose --na-action omit.")
    if(!any(complete)) stop("No complete regression observations.")
    indices <- which(complete)
    if(any(!complete)) notice(sprintf("Omitted %d incomplete input rows.",sum(!complete)))
    cases <- droplevels(cases[indices,,drop=FALSE]);w <- w[indices]
    for(i in seq_along(xs)) if(xs[i] %in% factors) {
        nm <- internal[i];ref <- q$references[[xs[i]]]
        if (!is.null(ref)) {
            if (!ref %in% levels(cases[[nm]])) stop("Unobserved reference level for ",xs[i],": ",ref)
            cases[[nm]] <- stats::relevel(cases[[nm]],ref=ref)
        }
    }
    if(!is.null(tr)) cases$.response <- cbind(cases$.response,tr[indices]-cases$.response)
    # Only project-generated symbols enter the formula. All user names and levels remain data.
    rhs <- if(length(internal)) paste(internal,collapse=" + ") else "1"
    formula <- stats::as.formula(paste(".response ~",rhs,if(!q$intercept) "-1" else ""))
    fit <- if(q$family=="gaussian") stats::lm(formula,data=cases,weights=w,na.action=stats::na.fail) else
        stats::glm(formula,data=cases,weights=w,family=if(q$family=="binomial") stats::binomial("logit") else stats::quasibinomial("logit"),na.action=stats::na.fail)
    if (!is.null(fit$converged) && !fit$converged) notice("Original glm did not converge. Inspect the coefficients, scale and separation.")
    b <- stats::coef(fit); mm <- stats::model.matrix(fit)
    if(fit$rank < length(b)) notice("Aliased coefficients are retained as NA. Check the rank of the model design.")
    summary_fit <- summary(fit);tab <- summary_fit$coefficients
    lookup <- match(names(b),rownames(tab))
    se <- tab[lookup,2]; statistic <- tab[lookup,3]; pval <- tab[lookup,4]
    assignment <- attr(mm,"assign")
    labels <- names(b); variable <- level <- rep("",length(b))
    for(i in which(assignment>0)) {
        j <- assignment[i];variable[i] <- xs[j]
        level[i] <- substring(names(b)[i],nchar(internal[j])+1)
        labels[i] <- paste0(xs[j],level[i])
    }
    alpha <- (1-q$confidence)/2
    crit <- if(q$family=="binomial") stats::qnorm(1-alpha) else stats::qt(1-alpha,df=stats::df.residual(fit))
    lo <- b-crit*se;hi <- b+crit*se
    if (q$ci=="profile") {
        if(getRversion()<"4.4.0" && !requireNamespace("MASS",quietly=TRUE))
            skip("Install the recommended MASS package in this R library for original binomial profile intervals.")
        ci <- suppressMessages(stats::confint(fit,level=q$confidence))
        if(is.null(dim(ci))) ci <- matrix(ci,ncol=2,dimnames=list(names(b)[!is.na(b)],NULL))
        lo <- ci[match(names(b),rownames(ci)),1];hi <- ci[match(names(b),rownames(ci)),2]
    }
    logistic <- q$family!="gaussian"
    results <- data.frame(term=labels,variable=variable,level=level,estimate=unname(b),std_error=se,
        statistic=statistic,p_value=pval,lower=lo,upper=hi,ci_method=q$ci,
        odds_ratio=if(logistic) exp(b) else NA_real_,odds_ratio_lower=if(logistic) exp(lo) else NA_real_,
        odds_ratio_upper=if(logistic) exp(hi) else NA_real_,stringsAsFactors=FALSE,row.names=NULL)
    save_table(results,"coefficients.tsv")
    save_table(data.frame(input_row=indices,response=y[indices],fitted=as.numeric(stats::fitted(fit)),
        residual=as.numeric(stats::residuals(fit,type="response"))),"fitted.tsv")
    if (q$family=="gaussian") {
        save_table(data.frame(rows=length(indices),rank=fit$rank,df_residual=stats::df.residual(fit),
            r_squared=summary_fit$r.squared,adjusted_r_squared=summary_fit$adj.r.squared,
            residual_standard_error=summary_fit$sigma),"model.tsv")
    }
    list(family=q$family,na_action=q$na_action,rows_used=length(indices),rows_omitted=sum(!complete),
        rank=fit$rank,df_residual=stats::df.residual(fit),dispersion=summary_fit$dispersion,
        converged=if(is.null(fit$converged)) TRUE else fit$converged,intercept=q$intercept,ci_method=q$ci,
        confidence=q$confidence,reference_levels=as.list(setNames(lapply(match(factors,xs),function(k) levels(cases[[internal[k]]])[1]),factors)))
}

contingencies <- function() {
    needed("id")
    if(any(!nzchar(data$id))) stop("Contingency IDs must be nonblank.")
    long <- all(c("row","column","count") %in% names(data))
    if(!long) needed(c("a","b","c","d"))
    if(!is.null(q$adjust_group)) needed(q$adjust_group)
    ids <- unique(data$id)
    parts <- split(seq_len(nrow(data)),factor(data$id,levels=ids))
    tests <- cells <- vector("list",length(ids))
    for(k in seq_along(ids)) {
        t <- data[parts[[k]],,drop=FALSE]
        group <- if(is.null(q$adjust_group)) NA_character_ else unique(t[[q$adjust_group]])
        if(length(group)!=1L || (!is.null(q$adjust_group) && !nzchar(group))) stop("Each table id must belong to one nonblank adjustment group: ",ids[k])
        if(long) {
            r <- unique(t$row);c <- unique(t$column)
            if(any(!nzchar(c(r,c))) || length(r)<2 || length(c)<2 || anyDuplicated(t[c("row","column")]) ||
               nrow(t)!=length(r)*length(c)) stop("Supply one count for every row-by-column combination in table ",ids[k])
            x <- matrix(0,nrow=length(r),ncol=length(c),dimnames=list(r,c))
            x[cbind(match(t$row,r), match(t$column,c))] <- num(t$count,"count")
        } else {
            if(nrow(t)!=1L) stop("Compact tables require one row per distinct id: ",ids[k])
            x <- matrix(num(unlist(t[c("a","b","c","d")],use.names=FALSE),"a,b,c,d"),
                nrow=2,byrow=TRUE,dimnames=list(c("row1","row2"),c("column1","column2")))
        }
        if(any(x<0 | x!=floor(x)) || sum(x)<=0 || any(x>.Machine$integer.max)) stop("Supply nonnegative integer counts with a positive total in ",ids[k])
        two <- identical(dim(x),c(2L,2L))
        if (q$operation=="fisher-original") {
            if (!two && (q$alternative!="two.sided" || q$odds!=1)) stop("Directional alternatives and specified null odds apply to 2-by-2 Fisher tables.")
            z <- stats::fisher.test(x,alternative=q$alternative,or=q$odds,conf.level=q$confidence,workspace=q$workspace)
            tests[[k]] <- data.frame(id=ids[k],rows=nrow(x),columns=ncol(x),total=sum(x),p_value=z$p.value,
                conditional_odds_ratio=if(two) unname(z$estimate) else NA_real_,
                lower=if(two) z$conf.int[1] else NA_real_,upper=if(two) z$conf.int[2] else NA_real_,
                alternative=q$alternative,stringsAsFactors=FALSE)
        } else {
            z <- stats::chisq.test(x,correct=q$correct)
            tests[[k]] <- data.frame(id=ids[k],rows=nrow(x),columns=ncol(x),total=sum(x),
                statistic=unname(z$statistic),df=unname(z$parameter),p_value=z$p.value,method=z$method,stringsAsFactors=FALSE)
            labels <- expand.grid(row=rownames(x),column=colnames(x),KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
            cells[[k]] <- data.frame(id=ids[k],labels,observed=as.vector(x),expected=as.vector(z$expected),
                std_residual=as.vector(z$stdres),p_value=z$p.value,adjust_group=group,stringsAsFactors=FALSE)
            if(any(!is.finite(z$stdres)) || !is.finite(z$p.value)) notice(paste("Non-estimable Pearson results in table",ids[k],"; inspect empty margins."))
        }
    }
    save_table(do.call(rbind,tests),"tests.tsv")
    if(q$operation=="contingency-original") {
        cells <- do.call(rbind,cells); cells$p_adjusted_bh <- NA_real_
        if(!is.null(q$adjust_group)) {
            groups <- split(seq_len(nrow(cells)),cells$adjust_group)
            for(i in groups) cells$p_adjusted_bh[i] <- stats::p.adjust(cells$p_value[i],method="BH")
        }
        save_table(cells,"residuals.tsv")
    }
    list(tables=length(ids),adjust_group=q$adjust_group)
}

inverse_variance <- function() {
    needed(c("id","fold","beta","se"))
    if(any(!nzchar(data$id) | !nzchar(data$fold)) || anyDuplicated(data[c("id","fold")]))
        stop("Supply one nonblank id and distinct fold per estimate within id.")
    beta <- num(data$beta,"beta");se <- num(data$se,"se")
    if(any(se<=0)) stop("All per-fold standard errors must be positive.")
    ids <- unique(data$id)
    parts <- split(seq_len(nrow(data)),factor(data$id,levels=ids))
    result <- lapply(seq_along(ids),function(k) {
        idx <- parts[[k]];w <- 1/(se[idx]^2);est <- sum(w*beta[idx])/sum(w);std <- sqrt(1/sum(w))
        if(!is.finite(est) || !is.finite(std) || std<=0) stop("Numerically undefined inverse-variance calculation for ",ids[k])
        z <- est/std
        data.frame(id=ids[k],folds=length(idx),beta=est,se=std,z=z,p_value=2*stats::pnorm(-abs(z)),stringsAsFactors=FALSE)
    })
    save_table(do.call(rbind,result),"ivw.tsv")
    list(tests=length(ids))
}

metrics <- withCallingHandlers(switch(q$operation,
    "regression-original"=regression(),"fisher-original"=contingencies(),"contingency-original"=contingencies(),
    "ivw-original"=inverse_variance(),stop("Unknown operation")), warning=function(w) {
        notice(conditionMessage(w)); invokeRestart("muffleWarning")
    })
info <- c(info,metrics)
info$warnings <- as.list(notices)
jsonlite::write_json(info,file.path(out,"runtime.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA,na="null")
