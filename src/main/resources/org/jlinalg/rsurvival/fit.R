# SPDX-License-Identifier: GPL-3.0-or-later
# Fixed worker for ordinary binary-event survival outcomes. User fields become symbols, never parsed code.
argv <- commandArgs(trailingOnly=TRUE)
skip <- function(action) { message(action); quit(status=3L) }
if (!requireNamespace("jsonlite", quietly=TRUE)) skip("Install jsonlite in the selected R library.")
if (!requireNamespace("survival", quietly=TRUE)) skip("Install survival in the selected R library.")
suppressPackageStartupMessages(library(survival))
q <- jsonlite::fromJSON(argv[1], simplifyVector=TRUE)
out <- argv[2]
version <- as.character(utils::packageDescription("survival")[["Version"]])
if (!is.null(q$expected_version) &&
    package_version(version) != package_version(q$expected_version)) {
    skip(sprintf("Installed survival %s, requested %s. Select an Rscript with the requested R library.", version,q$expected_version))
}
if (!is.null(q$contrasts)) {
    if (!requireNamespace("multcomp", quietly=TRUE))
        skip(paste("Install multcomp", q$multcomp_version, "in the selected R library to test named contrasts."))
    multcomp_version <- utils::packageDescription("multcomp")[["Version"]]
    if (package_version(multcomp_version) != package_version(q$multcomp_version))
        skip(paste("Installed multcomp", multcomp_version, "but requested", q$multcomp_version,
                   ". Select the matching --rscript or set --multcomp-version."))
}
if (q$operation=="km-plot") {
    if (!requireNamespace(q$engine,quietly=TRUE))
        skip(sprintf("Install %s %s and its dependencies in this R library, or select another --rscript.",q$engine,q$engine_version))
    actual_engine <- utils::packageDescription(q$engine)[["Version"]]
    if (package_version(actual_engine)!=package_version(q$engine_version))
        skip(sprintf("Installed %s %s; select an Rscript with the requested plotting release %s.",q$engine,actual_engine,q$engine_version))
}
options(digits=17, contrasts=c("contr.treatment", "contr.poly"))
warnings <- character()
counts <- list()
notify <- function(text) warnings <<- unique(c(warnings,text))
table_out <- function(file, x) {
    counts[[file]] <<- nrow(x)
    write.table(x,file.path(out,file),sep="\t",quote=TRUE,qmethod="double",
                row.names=FALSE,col.names=TRUE,na="NA",fileEncoding="UTF-8")
}
present <- function(x) !is.null(x) && length(x)>0L
symbols <- function(x) lapply(x, as.name)
column <- function(x) if (present(x)) x else character()
num <- function(x,k) {
    v <- suppressWarnings(as.numeric(x))
    if (any(!is.na(x) & (is.na(v) | !is.finite(v)))) stop(sprintf("Expected finite numeric values in column %s",k),call.=FALSE)
    v
}
render_plot <- function(model,form,x) {
    model$call <- call("survfit",formula=form,data=as.name("x"))
    labels <- function(z) if ("strata" %in% names(z)) as.character(z$strata) else rep("all",nrow(z))
    grDevices::pdf(file.path(out,"survival.pdf"),width=8,height=6,useDingbats=FALSE)
    on.exit(grDevices::dev.off())
    if(q$engine=="survminer") {
        graph <- survminer::ggsurvplot(model,data=x,fun=if(q$scale=="risk") "event" else NULL,
                 conf.int=q$show_ci,censor=q$censor,risk.table=q$risk_table)
        print(graph)
        body <- graph$plot$data
        at_risk <- graph$data.survtable
        estimate <- body$surv
    } else {
        graph <- ggsurvfit::ggsurvfit(model,type=q$scale)
        if(q$show_ci) graph <- graph + ggsurvfit::add_confidence_interval()
        if(q$censor) graph <- graph + ggsurvfit::add_censor_mark()
        body <- graph$data
        # Use the same time grid for the original tables, visible labels and exported values.
        ticks <- pretty(c(0,max(model$time))); ticks <- ticks[ticks>=0 & ticks<=max(model$time)]
        prep <- getFromNamespace(".prepare_data_for_risk_tables","ggsurvfit")
        at_risk <- prep(data=body,times=ticks,combine_groups=FALSE)
        if(q$risk_table) graph <- graph + ggsurvfit::add_risktable(times=ticks,risktable_stats="n.risk")
        print(ggsurvfit::ggsurvfit_build(graph))
        estimate <- body$estimate
    }
    table_out("plot-data.tsv",data.frame(stratum=labels(body),time=body$time,n_risk=body$n.risk,
            n_event=body$n.event,n_censor=body$n.censor,estimate=estimate))
    table_out("risk-table.tsv",data.frame(stratum=labels(at_risk),time=at_risk$time,n_risk=at_risk$n.risk))
}
write_ph <- function(model) {
    zph <- survival::cox.zph(model)
    tests <- zph$table
    table_out("ph-test.tsv", data.frame(term=rownames(tests), chisq=tests[, "chisq"],
              df=tests[, "df"], p_value=tests[, "p"], row.names=NULL))
    residuals <- as.matrix(zph$y)
    n <- nrow(residuals)
    strata <- if (is.null(zph$strata)) rep("all", n) else as.character(zph$strata)
    if (length(zph$time) != n || length(zph$x) != n || length(strata) != n)
        stop("The original cox.zph result has inconsistent event axes.")
    table_out("ph-residuals.tsv", data.frame(
        event_index=rep(seq_len(n), ncol(residuals)), time=rep(zph$time, ncol(residuals)),
        transformed_time=rep(zph$x, ncol(residuals)), stratum=rep(strata, ncol(residuals)),
        term=rep(colnames(residuals), each=n), scaled_schoenfeld=as.vector(residuals)))
}

write_contrasts <- function(model, weights, confidence) {
    terms <- names(stats::coef(model))
    rows <- lapply(names(weights), function(label) {
        values <- unlist(weights[[label]], use.names=TRUE)
        missing <- setdiff(names(values), terms)
        if (length(missing))
            stop(paste("Unknown fitted coefficient in contrast", label, ":", paste(missing, collapse=", "),
                       ". Use the term names in coefficients.tsv."))
        hypothesis <- matrix(0, nrow=1L, ncol=length(terms), dimnames=list(label, terms))
        hypothesis[1L, names(values)] <- values
        test <- multcomp::glht(model, linfct=hypothesis)
        result <- summary(test)$test
        limits <- stats::confint(test, level=confidence)$confint
        if (!is.finite(result$coefficients[1L]) || !is.finite(result$sigma[1L]) || result$sigma[1L] <= 0)
            stop(paste("Contrast", label, "has an undefined estimate or nonpositive variance. Check its weights and terms."))
        data.frame(contrast=label, estimate=unname(result$coefficients[1L]),
                   hazard_ratio=exp(unname(result$coefficients[1L])), std_error=unname(result$sigma[1L]),
                   statistic=unname(result$tstat[1L]), p_value=unname(as.numeric(result$pvalues)[1L]),
                   lower=exp(limits[1L, "lwr"]), upper=exp(limits[1L, "upr"]), row.names=NULL)
    })
    table_out("contrasts.tsv", do.call(rbind, rows))
}

fit <- function() {
    con <- if (endsWith(tolower(q$input),".gz")) gzfile(q$input,open="rt",encoding="UTF-8") else file(q$input,open="rt",encoding="UTF-8")
    on.exit(close(con))
    x <- withCallingHandlers(read.delim(con,colClasses="character",check.names=FALSE,quote='"',
          na.strings=c("","NA"),comment.char="",fill=FALSE,blank.lines.skip=FALSE),
          warning=function(w) {if (grepl("invalid input|embedded nul|EOF within quoted",conditionMessage(w),ignore.case=TRUE))
                                      stop("Malformed input. Re-export the complete UTF-8 TSV with balanced double quotes.",call.=FALSE)})
    if (!nrow(x) || anyDuplicated(names(x)) || any(!nzchar(names(x)))) stop("Provide nonempty data with unique, named columns.")
    predictor <- column(q$covariates); group <- column(q$group); strata_vars <- column(q$strata)
    factors <- column(q$factors); weights <- column(q$weights); ident <- column(q$id)
    start <- column(q$start); used <- unique(c(q$time,q$event,start,predictor,group,strata_vars,weights,ident))
    absent <- setdiff(used,names(x))
    if(length(absent)) stop(paste("Missing input columns:",paste(absent,collapse=", ")))
    response <- c(start,q$time,q$event)
    if(anyDuplicated(response) || length(intersect(response,c(predictor,group,strata_vars,weights,ident))))
        stop("Select distinct response fields, separate from model and grouping variables.")
    n_in <- nrow(x); x <- x[used]; number <- unique(c(q$time,q$event,start,weights,setdiff(predictor,factors)))
    for(k in number) x[[k]] <- num(x[[k]],k)
    if(any(!is.na(x[[q$event]]) & !(x[[q$event]] %in% c(0,1)))) stop("The event column must contain 0 (censored) or 1 (event).")
    for(k in c(q$time,start)) if(any(x[[k]]<0,na.rm=TRUE)) stop("Follow-up times must be nonnegative.")
    if(length(start) && any(x[[start]]>=x[[q$time]],na.rm=TRUE)) stop("Every observed start time must precede its stop time.")
    if(length(weights) && any(x[[weights]]<=0,na.rm=TRUE)) stop("Use strictly positive case weights.")
    keep <- complete.cases(x)
    if(any(!keep)) {
        if(q$na_action=="fail") stop(sprintf("Missing model values in %d rows; use --na-action omit to exclude them.",sum(!keep)))
        notify(sprintf("Omitted %d of %d rows with missing model fields.",sum(!keep),n_in))
    }
    row_ids <- which(keep);x <- x[keep,,drop=FALSE]
    if(!nrow(x)) stop("No complete observations remain.")
    levels_used <- list()
    for(k in unique(c(factors,group,strata_vars))) {
        x[[k]] <- factor(x[[k]])
        ref <- q$reference_levels[[k]]
        if(present(ref)) {
            if(!ref %in% levels(x[[k]])) stop(paste("Unobserved reference level for",k,":",ref))
            x[[k]] <- relevel(x[[k]],ref)
        }
        levels_used[[k]] <- as.list(levels(x[[k]]))
    }
    lhs <- as.call(c(list(as.name("Surv")),symbols(c(start,q$time,q$event))))
    terms <- symbols(if(q$operation=="coxph") predictor else group)
    if(present(q$interactions)) {
        for(i in seq_len(nrow(q$interactions))) terms <- c(terms,list(call(":",as.name(q$interactions[i,1]),as.name(q$interactions[i,2]))))
    }
    if(present(q$time_interactions))
        terms <- c(terms,lapply(q$time_interactions,function(k) call("tt",as.name(k))))
    if(length(strata_vars)) terms <- c(terms,list(as.call(c(list(as.name("strata")),symbols(strata_vars)))))
    rhs <- if(length(terms)) Reduce(function(a,b) call("+",a,b),terms) else 1
    form <- as.formula(call("~",lhs,rhs),env=environment())
    arguments <- list(formula=form,data=x,na.action=na.fail)
    if(length(weights)) arguments$weights <- x[[weights]]
    if(length(ident)) arguments$id <- x[[ident]]
    events <- sum(x[[q$event]])
    if(!events) notify("No observed events remain. Inferential estimates and confidence bounds may be undefined.")
    if(q$operation=="coxph") {
        arguments$ties <- q$ties
        if(present(q$time_interactions)) {
            if(q$time_transform=="log" && any(x[[q$time]][x[[q$event]]==1]<=0)) stop("Log time interactions require positive event times.")
            arguments$tt <- if(q$time_transform=="log") function(x,t,...) x*log(t) else function(x,t,...) x*t
        }
        if (isTRUE(q$ph_test)) arguments$x <- TRUE
        model <- do.call(coxph,arguments)
        sm <- summary(model,conf.int=q$confidence)
        co <- sm$coefficients; ci <- sm$conf.int
        if(!is.matrix(co) || !NROW(co)) stop("Cox model returned no coefficient rows. Check covariates and variation.")
        se <- if("robust se" %in% colnames(co)) "robust se" else "se(coef)"
        table_out("coefficients.tsv",data.frame(term=rownames(co),estimate=co[,"coef"],hazard_ratio=co[,"exp(coef)"],
            std_error=co[,se],statistic=co[,"z"],p_value=co[,ncol(co)],lower=ci[,3],upper=ci[,4],row.names=NULL))
        if(anyNA(co[,"coef"])) notify("At least one original Cox coefficient is undefined. Inspect collinear covariates, event counts and factor levels.")
        cov <- as.matrix(vcov(model))
        table_out("variance.tsv",data.frame(row=rep(rownames(co),ncol(cov)),column=rep(rownames(co),each=nrow(cov)),
                                            covariance=as.vector(cov)))
        if(present(q$time_interactions)) {
            table_out("expanded-predictors.tsv",data.frame(expanded_row=seq_along(model$linear.predictors),linear_predictor=as.numeric(model$linear.predictors)))
        } else table_out("fitted.tsv",data.frame(input_row=row_ids,linear_predictor=as.numeric(model$linear.predictors)))
        if (isTRUE(q$ph_test)) write_ph(model)
        if (!is.null(q$contrasts)) write_contrasts(model, q$contrasts, q$confidence)
        tests <- list(likelihood_ratio=sm$logtest,wald=sm$waldtest,score=sm$sctest)
        tests <- tests[lengths(tests)==3L]
        if(length(tests)) {
            z <- do.call(rbind, tests)
            table_out("model-tests.tsv",data.frame(test=names(tests),statistic=z[,1],df=z[,2],p_value=z[,3],row.names=NULL))
        }
    } else if(q$operation %in% c("survfit","km-plot")) {
        arguments$conf.int <- q$confidence; arguments$conf.type <- q$conf_type
        model <- do.call(survfit,arguments)
        curve <- summary(model,censored=TRUE)
        labels <- if(is.null(model$strata)) "all" else names(model$strata)
        stratum <- if(is.null(curve$strata)) rep("all",length(curve$time)) else as.character(curve$strata)
        vals <- function(v,n) if(is.null(v)) rep(NA_real_,n) else as.numeric(v)
        table_out("curve.tsv",data.frame(stratum=stratum,time=curve$time,n_risk=curve$n.risk,n_event=curve$n.event,
            n_censor=curve$n.censor,survival=curve$surv,std_error=vals(curve$std.err,length(stratum)),
            lower=vals(curve$lower,length(stratum)),upper=vals(curve$upper,length(stratum))))
        mt <- curve$table
        if(!is.matrix(mt)) mt <- matrix(mt,nrow=1,dimnames=list(labels,names(mt)))
        bound <- function(suffix) {k <- grep(suffix,colnames(mt));if(length(k)) mt[,k[1]] else rep(NA_real_,length(labels))}
        table_out("medians.tsv",data.frame(stratum=labels,n=as.numeric(model$n),events=as.numeric(mt[,"events"]),
                median=as.numeric(mt[,"median"]),lower=bound("LCL$"),upper=bound("UCL$"),row.names=NULL))
        if(any(mt[,"events"]==0)) notify("One or more Kaplan-Meier strata contain zero observed events.")
        if(anyNA(mt[,"median"])) notify("Median survival was not reached in one or more strata. Undefined medians and confidence limits are retained as NA.")
        if(q$operation=="km-plot") render_plot(model,form,x)
    } else {
        arguments$rho <- q$rho
        model <- do.call(survdiff,arguments)
        groups <- names(model$n);observed <- as.matrix(model$obs);expected <- as.matrix(model$exp)
        n <- length(groups)
        if(n<2L || nrow(observed)!=n) stop("At least two observed groups are required for a log-rank comparison.")
        total_exp <- rowSums(expected);df <- sum(total_exp>0)-1L
        p <- if(present(model$pvalue)) model$pvalue else if(df<0 || !is.finite(model$chisq)) NA_real_ else pchisq(model$chisq,df,lower.tail=FALSE)
        table_out("test.tsv",data.frame(chisq=model$chisq,df=df,p_value=p))
        table_out("groups.tsv",data.frame(group=groups,n=as.numeric(model$n),observed=rowSums(observed),expected=total_exp))
        s <- if(is.null(model$strata)) "all" else names(model$strata)
        table_out("strata.tsv",data.frame(group=rep(groups,ncol(expected)),stratum=rep(s,each=n),
                                 observed=as.vector(observed),expected=as.vector(expected)))
        table_out("variance.tsv",data.frame(row=rep(groups,n),column=rep(groups,each=n),covariance=as.vector(model$var)))
        if(any(rowSums(observed)==0)) notify("At least one tested group has no weighted observed events.")
        if(df<1 || !is.finite(p)) notify("Fewer than two groups are informative. Inspect the original degrees of freedom and P value.")
    }
    receipt <- list(operation=q$operation,survival_version=version,r_version=R.version.string,input_sha256=q$input_sha256,
                    n_input=n_in,n_used=nrow(x),n_omitted=n_in-nrow(x),events=events,
                    formula=paste(deparse(form),collapse=" "),factor_levels=levels_used,
                    output_rows=counts,warnings=as.list(warnings))
    if (isTRUE(q$ph_test)) {
        receipt$ph_transform <- "km"
        receipt$ph_terms <- TRUE
        receipt$ph_singledf <- FALSE
        receipt$ph_global <- TRUE
    }
    if (!is.null(q$contrasts)) {
        receipt$multcomp_version <- multcomp_version
        receipt$contrasts_sha256 <- q$contrasts_sha256
        receipt$contrast_method <- "Separate two-sided, single-hypothesis multcomp::glht tests with hazard-ratio intervals"
    }
    if(q$operation=="km-plot") { receipt$engine <- q$engine; receipt$engine_version <- actual_engine; receipt$scale <- q$scale }
    jsonlite::write_json(receipt,file.path(out,"runtime.json"),auto_unbox=TRUE,pretty=TRUE,na="null",digits=NA)
}
tryCatch(withCallingHandlers(fit(),warning=function(w) {notify(conditionMessage(w));invokeRestart("muffleWarning")}),
         error=function(e) {message(conditionMessage(e));quit(status=2L)})
