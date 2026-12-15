# SPDX-License-Identifier: GPL-3.0-or-later
# Fit an allowlisted data-column formula with a locally installed lme4.
arguments <- commandArgs(trailingOnly = TRUE)
skip <- function(text) {
    writeLines(paste("SKIP3.", text), stderr())
    quit(save = "no", status = 3L)
}
fail <- function(text) stop(text, call. = FALSE)

check_expression <- function(expr, columns, depth = 0L) {
    if (depth > 64L) fail("Simplify the model formula to at most 64 nested terms.")
    if (is.symbol(expr)) {
        term <- as.character(expr)
        if (!(term %in% columns) || term %in% c(".", "...") || grepl("^\\.\\.[0-9]+$", term))
            fail(paste("Unknown or reserved data column in model:", term))
        return(invisible(NULL))
    }
    if (is.numeric(expr) && length(expr) == 1L && is.finite(expr)) return(invisible(NULL))
    if (!is.call(expr) || !is.symbol(expr[[1L]])) fail("Use named columns and supported model-formula operators.")
    op <- as.character(expr[[1L]])
    if (op=="relevel") {
        nm <- names(as.list(expr))
        if (length(expr)!=3L || !is.character(expr[[3L]]) || length(expr[[3L]])!=1L ||
            (!is.null(nm) && (any(nzchar(nm[1:2])) || !(nm[3L] %in% c("","ref")))))
            fail("Use relevel(factor(column), ref=\"reference level\").")
        check_expression(expr[[2L]], columns, depth+1L)
        return(invisible(NULL))
    }
    arities <- list("~"=2L, "+"=1:2, "-"=1:2, "*"=2L, "/"=2L, ":"=2L, "^"=2L,
                    "("=1L, "|"=2L, "||"=2L, "I"=1L, "log"=1:2, "log1p"=1L, "log2"=1L,
                    "log10"=1L, "exp"=1L, "sqrt"=1L, "abs"=1L, "scale"=1L,
                    "factor"=1L, "as.factor"=1L, "as.numeric"=1L, "offset"=1L,
                    "cbind"=2L)
    if (is.null(arities[[op]]) || !((length(expr)-1L) %in% arities[[op]]) || (op=="~" && depth!=0L))
        fail(paste("Unsupported model-formula function, operator or arity:", op))
    if (any(nzchar(names(as.list(expr))))) fail("Use positional model terms and named input columns.")
    for (i in seq.int(2L, length(expr))) check_expression(expr[[i]], columns, depth+1L)
}
model_formula <- function(text, columns) {
    if (length(text) != 1L || nchar(text, type="bytes") > 16384L) fail("Supply a single model formula up to 16 KiB.")
    parsed <- parse(text=text, keep.source=FALSE)
    if (length(parsed)!=1L || !is.call(parsed[[1L]]) || !identical(parsed[[1L]][[1L]], as.name("~")))
        fail("Use one two-sided fixed/random-effects formula.")
    check_expression(parsed[[1L]], columns)
    stats::as.formula(parsed[[1L]], env=new.env(parent=asNamespace("stats")))
}
read_data <- function(path) {
    # Read character fields first to retain grouping labels such as 01 and 001.
    tab <- withCallingHandlers(utils::read.delim(path, sep="\t", quote="\"", comment.char="",
        check.names=FALSE, colClasses="character", na.strings=c("NA",""), fileEncoding="UTF-8",
        fill=FALSE, row.names=NULL, blank.lines.skip=FALSE, stringsAsFactors=FALSE),
        warning=function(w) fail(paste("Check the UTF-8 tab-separated input:", conditionMessage(w))))
    if (!nrow(tab) || !ncol(tab) || anyDuplicated(names(tab)) || any(!nzchar(names(tab))))
        fail("Supply a nonempty TSV with distinct, nonempty column headings.")
    number_pattern <- "^[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?$"
    for (k in seq_along(tab)) {
        x <- tab[[k]]
        present <- x[!is.na(x)]
        if (length(present) && all(grepl(number_pattern, present, perl=TRUE)) &&
                !any(grepl("^[+-]?0[0-9]", present))) {
            x <- as.numeric(x)
            if (any(is.infinite(x))) fail(paste("Out-of-range numeric value in", names(tab)[k]))
        }
        tab[[k]] <- x
    }
    tab
}
write_tsv <- function(table, name, destination) {
    path <- file.path(destination, name)
    for (k in which(vapply(table,is.character,logical(1)))) {
        col <- table[[k]]
        escaped <- !is.na(col) & grepl('["\t\r\n]',col)
        col[escaped] <- paste0('"',gsub('"','""',col[escaped],fixed=TRUE),'"')
        table[[k]] <- col
    }
    write.table(table, file=path, sep="\t", quote=FALSE,
                row.names=FALSE, col.names=TRUE, na="NA", qmethod="double", fileEncoding="UTF-8")
}
fit <- function() {
    if (length(arguments)!=2L) fail("Expected a JSON request file and output directory.")
    if (!requireNamespace("jsonlite", quietly=TRUE)) skip("Install jsonlite for the selected Rscript.")
    if (!requireNamespace("lme4", quietly=TRUE)) skip("Install lme4 and restore its compiled dependencies for the selected Rscript.")
    opt <- jsonlite::fromJSON(arguments[[1L]], simplifyVector=TRUE)
    dest <- arguments[[2L]]
    release <- utils::packageDescription("lme4", fields="Version")
    if (!is.null(opt$expected_version) && !identical(as.character(release), opt$expected_version)) {
        if (!isTRUE(tryCatch(package_version(release)==package_version(opt$expected_version),error=function(e) FALSE)))
            skip(paste("Installed lme4", release, "does not match expected version", opt$expected_version, ". Select the matching R library."))
    }
    if (!file.exists(opt$input)) skip("Restore the named local input TSV.")
    data <- read_data(opt$input)
    formula <- model_formula(opt$formula, names(data))
    if (!length(lme4::findbars(formula))) fail("Include at least one random-effect term, e.g. (1 | donor).")
    if (!opt$family %in% c("gaussian","binomial","poisson","negative-binomial")) fail("Unsupported lme4 family.")
    counts <- opt$family %in% c("poisson","negative-binomial")
    if (counts) {
        frame <- stats::model.frame(lme4::subbars(formula), data, na.action=stats::na.omit)
        response <- stats::model.response(frame)
        if (!is.numeric(response) || !is.null(dim(response)) || any(!is.finite(response) | response < 0 | response != floor(response)))
            fail("Poisson and negative-binomial responses must be finite nonnegative integer counts.")
        if (opt$family=="negative-binomial" && !requireNamespace("MASS",quietly=TRUE))
            skip("Install MASS and lme4 in the selected R library for glmer.nb.")
    }
    gaussian <- opt$family=="gaussian"
    if (isTRUE(opt$anova) && !gaussian) fail("--anova true provides a single-model sequential Gaussian ANOVA.")
    if ((gaussian && !is.null(opt$n_agq)) || (!gaussian && !is.null(opt$reml)))
        fail("Use REML for Gaussian models and nAGQ for generalized mixed models.")
    satterthwaite <- identical(opt$df_method,"satterthwaite")
    if (satterthwaite && !gaussian) fail("Satterthwaite inference requires a Gaussian model.")
    if (satterthwaite && !requireNamespace("lmerTest",quietly=TRUE)) skip("Install lmerTest in the selected R library for Satterthwaite inference.")
    config <- list()
    if (!is.null(opt$optimizer)) {
        allowed <- c("bobyqa","Nelder_Mead","nloptwrap","nlminbwrap")
        if (!(opt$optimizer %in% allowed)) fail("Unsupported optimizer. Choose a documented lme4 optimizer.")
        config$optimizer <- opt$optimizer
    }
    if (!is.null(opt$maxfun)) {
        if (is.null(opt$optimizer) || !opt$optimizer %in% c("bobyqa","Nelder_Mead"))
            fail("--maxfun needs --optimizer bobyqa or Nelder_Mead, which accept the maxfun setting.")
        config$optCtrl <- list(maxfun=opt$maxfun)
    }
    if (!is.null(opt$calc_derivs)) config$calc.derivs <- opt$calc_derivs
    warnings_seen <- character()
    record <- function(text) warnings_seen <<- unique(c(warnings_seen, text))
    result <- withCallingHandlers({
        opts <- list(formula=formula, data=data, na.action=stats::na.omit)
        if (!is.null(opt$weights)) {
            if (!(opt$weights %in% names(data)) || !is.numeric(data[[opt$weights]]) ||
                any(data[[opt$weights]] < 0, na.rm=TRUE)) fail("Supply a numeric nonnegative prior-weight column.")
            opts$weights <- data[[opt$weights]]
        }
        if (gaussian) {
            opts$REML <- if (is.null(opt$reml)) TRUE else opt$reml
            opts$control <- do.call(lme4::lmerControl,config)
            if (satterthwaite) do.call(lmerTest::lmer,opts) else do.call(lme4::lmer,opts)
        } else {
            opts$nAGQ <- if (is.null(opt$n_agq)) 1L else opt$n_agq
            opts$control <- do.call(lme4::glmerControl,config)
            if (opt$family=="negative-binomial") {
                do.call(lme4::glmer.nb, opts)
            } else {
                opts$family <- if (counts) stats::poisson(link="log") else stats::binomial(link="logit")
                do.call(lme4::glmer, opts)
            }
        }
    },warning=function(w) {record(conditionMessage(w));invokeRestart("muffleWarning")},
      message=function(m) {record(trimws(conditionMessage(m)));invokeRestart("muffleMessage")})
    tab <- withCallingHandlers(coef(summary(result)),warning=function(w){record(conditionMessage(w));invokeRestart("muffleWarning")})
    stat_name <- if (gaussian) "t value" else "z value"
    if (counts) {
        write_tsv(data.frame(term=rownames(tab),z=tab[,"z value"],p_value=tab[,"Pr(>|z|)"],row.names=NULL),
                  "count-inference.tsv",dest)
    }
    if (satterthwaite) {
        if (!all(c("df","Pr(>|t|)") %in% colnames(tab))) fail("The requested lmerTest fit did not return degrees of freedom and P values.")
        write_tsv(data.frame(term=rownames(tab),df=tab[,"df"],p_value=tab[,"Pr(>|t|)"],row.names=NULL),"inference.tsv",dest)
    }
    write_tsv(data.frame(term=rownames(tab),estimate=tab[,1],std_error=tab[,2],statistic=tab[,stat_name],
              row.names=NULL), "fixed-effects.tsv",dest)
    random <- lme4::ranef(result,condVar=FALSE)
    conditional <- do.call(rbind,lapply(seq_along(random), function(i) {
        r <- random[[i]]
        do.call(rbind,lapply(seq_along(r),function(j) data.frame(group=names(random)[i],
              level=rownames(r),term=names(r)[j],estimate=as.numeric(r[[j]]))))
    }))
    write_tsv(conditional,"random-effects.tsv",dest)
    vc <- as.data.frame(lme4::VarCorr(result))
    write_tsv(data.frame(group=as.character(vc$grp),term1=as.character(vc$var1),term2=as.character(vc$var2),
              variance_covariance=vc$vcov,sd_correlation=vc$sdcor),"variance-components.tsv",dest)
    fitted_rows <- as.integer(rownames(stats::model.frame(result)))
    write_tsv(data.frame(row=fitted_rows,fitted=as.numeric(fitted(result)),
                         residual=as.numeric(residuals(result,type="response"))),"fitted.tsv",dest)
    if (isTRUE(opt$anova)) {
        anova_model <- if (satterthwaite) methods::as(result,"lmerMod") else result
        at <- stats::anova(anova_model)
        dfs <- intersect(c("npar","Df"),colnames(at))
        if (length(dfs)!=1L || !nrow(at) || !all(c("Sum Sq","Mean Sq","F value") %in% colnames(at)))
            fail("ANOVA requires a Gaussian model with at least one estimable non-intercept term.")
        write_tsv(data.frame(term=rownames(at),numerator_df=at[[dfs]],sum_squares=at[["Sum Sq"]],
                             mean_square=at[["Mean Sq"]],f_value=at[["F value"]],row.names=NULL),"anova.tsv",dest)
    }
    singular <- lme4::isSingular(result)
    if (singular) record("Singular random-effects fit. Inspect the estimated variances and correlations.")
    if (length(fitted_rows) != nrow(data)) record(paste(nrow(data)-length(fitted_rows),"input rows omitted by model-frame NA handling."))
    info <- result@optinfo
    if (!is.null(info$conv$lme4$messages)) for (m in as.character(info$conv$lme4$messages)) record(m)
    if (length(info$conv$opt) && any(info$conv$opt != 0)) record(paste("Optimizer returned convergence code", paste(info$conv$opt,collapse=",")))
    report <- list(operation="fit-original",lme4_version=as.character(release),r_version=R.version.string,
        input_sha256=opt$input_sha256,family=opt$family,formula=opt$formula,n_input=nrow(data),nobs=stats::nobs(result),
        fixed_terms=nrow(tab),random_terms=nrow(conditional),variance_components=nrow(vc),singular=singular,
        reml=if(gaussian)lme4::isREML(result) else NULL,n_agq=if(!gaussian)lme4::getME(result,"devcomp")$dims[["nAGQ"]] else NULL,
        optimizer=as.character(info$optimizer),requested_optimizer=opt$optimizer,maxfun=opt$maxfun,calc_derivs=opt$calc_derivs,
        df_method=if (satterthwaite) "satterthwaite" else "none",lmerTest_version=if(satterthwaite) as.character(utils::packageDescription("lmerTest",fields="Version")) else NULL,
        weights=opt$weights,optimizer_code=as.integer(info$conv$opt),convergence_messages=I(as.character(info$conv$lme4$messages)),
        log_likelihood=as.numeric(logLik(result)),model_criterion=if (gaussian && lme4::isREML(result)) lme4::REMLcrit(result) else deviance(result),
        criterion=if (gaussian && lme4::isREML(result)) "REML" else "deviance",
        warnings=I(warnings_seen))
    if (isTRUE(opt$anova)) {
        report$anova_method <- "lme4 single-model sequential ANOVA"
        report$anova_terms <- nrow(at)
    }
    if (counts) report$link <- stats::family(result)$link
    if (opt$family=="negative-binomial") report$negative_binomial_theta <- unname(lme4::getME(result,"glmer.nb.theta"))
    jsonlite::write_json(report,file.path(dest,"runtime.json"),auto_unbox=TRUE,digits=NA,pretty=TRUE,null="null",na="null")
}
options(digits=17, warn=1)
tryCatch(fit(),error=function(e){writeLines(paste("FAIL2. Check the formula, input types, random grouping and fit settings.",conditionMessage(e)),stderr());quit(save="no",status=2L)})
