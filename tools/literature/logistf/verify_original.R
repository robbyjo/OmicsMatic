# SPDX-License-Identifier: GPL-3.0-or-later
# Run in an empty research stage with Rscript --vanilla verify_original.R STAGE JAR
# Source: Breslow and Day, 1980, IARC; datasets::esoph, 88 published case/control cells.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, identical(as.character(packageVersion("logistf")), "1.26.1"))
stage <- normalizePath(args[1L], mustWork = TRUE)
jar <- normalizePath(args[2L], mustWork = TRUE)
cells <- datasets::esoph
idx <- rep(seq_len(nrow(cells)), cells$ncases + cells$ncontrols)
d <- data.frame(outcome = unlist(Map(function(a,b) c(rep(1L,a),rep(0L,b)), cells$ncases,cells$ncontrols)),
                age = as.numeric(cells$agegp)[idx], alcohol = as.numeric(cells$alcgp)[idx],
                tobacco = as.numeric(cells$tobgp)[idx])
d$known_offset <- 0.17 * (d$age - 3)
stopifnot(nrow(d) == 975, sum(d$outcome) == 200)
datafile <- file.path(stage, "case-control.tsv")
write.table(d, datafile, row.names = FALSE, sep = "\t", quote = FALSE)
near <- function(a,b) {
    stopifnot(identical(length(a), length(b)), all(is.finite(a)), all(is.finite(b)))
    max(abs(a - b))
}
check_case <- function(id, fixed, conf, offset, test) {
    path <- file.path(stage, id)
    cmd <- c("-jar",jar,"logistf","fit-original","--input",datafile,"--response","outcome",
             "--predictors","age,alcohol,tobacco","--test",test,"--null",as.character(fixed),
             "--expected-version","1.26.1","--out",path,"--no-config","--no-log")
    if (!is.null(conf)) cmd <- c(cmd,"--confidence",as.character(conf))
    if (offset) cmd <- c(cmd, "--offset","known_offset")
    log <- file.path(stage,paste0(id,".log"))
    code <- system2("java", shQuote(cmd), stdout = log, stderr = log)
    stopifnot(code == 0L)
    f <- outcome ~ age + alcohol + tobacco
    term <- match(test, c("(Intercept)","age","alcohol","tobacco"))
    d$o <- if (offset) d$known_offset else rep(0,nrow(d))
    fit <- logistf::logistf(f, data = d, offset = o, firth = TRUE, flic = FALSE,
                            pl = !is.null(conf), plconf = term, alpha = if (is.null(conf)) .05 else 1-conf)
    tt <- logistf::logistftest(fit, test = term, values = fixed)
    read <- function(name) read.delim(file.path(path,paste0(name,".tsv")), check.names=FALSE)
    beta <- read("coefficients"); cv <- read("covariance"); tst <- read("test")
    stopifnot(identical(beta$term,names(fit$coefficients)),identical(tst$term,test))
    ratio <- 2 * unname(tt$loglik[1] - tt$loglik[2])
    tests <- c(unname(tt$loglik),ratio,unname(tt$prob),pchisq(ratio,1,lower.tail=FALSE,log.p=TRUE))
    delta <- c(coefficients=near(beta$estimate,unname(fit$coefficients)), std_errors=near(beta$std_error,sqrt(diag(fit$var))),
               covariance=near(cv$covariance,as.vector(fit$var)), test=near(unlist(tst[1,3:7],use.names=FALSE), tests))
    stopifnot(identical(cv$term1,rep(beta$term,times=4)),identical(cv$term2,rep(beta$term,each=4)),isTRUE(tst$null_value == fixed))
    if (!is.null(conf)) {
        interval <- read("profile")
        delta["profile"] <- near(c(interval$lower,interval$upper),c(fit$ci.lower[term],fit$ci.upper[term]))
    } else stopifnot(!file.exists(file.path(path,"profile.tsv")))
    stopifnot(max(delta) < 1e-11)
    x <- model.matrix(f,d); prob <- plogis(drop(x %*% fit$coefficients)+d$o); w <- prob*(1-prob)
    ordinary <- solve(crossprod(x,x*w))
    h <- w*rowSums((x %*% ordinary)*x)
    augmented <- solve(crossprod(x,x*(w*(1+h))))
    list(case=id, rows=nrow(d), cases=sum(d$outcome), terms=4, coefficient_test=test,
         null_value=fixed, confidence=conf, offset=offset, largest_original_package_difference=as.list(delta),
         original_p_value=tst$p_value, stable_log_p=tst$log_p_value,
         original_covariance_vs_ordinary_max=near(as.vector(fit$var),as.vector(ordinary)),
         original_covariance_vs_augmented_max=near(as.vector(fit$var),as.vector(augmented)))
}
results <- list(check_case("ordinal",0,0.95,FALSE,"alcohol"), check_case("offset-nonzero",0.3,0.90,TRUE,"alcohol"),
                check_case("intercept",0,NULL,FALSE,"(Intercept)"))
jsonlite::write_json(results,file.path(stage,"measurement.json"),pretty=TRUE,auto_unbox=TRUE,digits=NA,null="null")
