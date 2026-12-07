args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(AllelicSeries))
library(testthat)
Sys.setenv(NOT_CRAN="false",TESTTHAT_IS_CHECKING="true")
set.seed(204)
run <- testthat::test_dir(normalizePath(args[1]),package="AllelicSeries",load_package="installed",
                          reporter=testthat::SilentReporter$new(),stop_on_warning=FALSE,stop_on_failure=FALSE)
d <- as.data.frame(run)
fields <- c("file","context","test","nb","failed","skipped","error","warning","passed")
tests <- d[intersect(fields,names(d))]
conditions <- lapply(run,function(x) {
    issues<-Filter(function(v)inherits(v,c("expectation_failure","expectation_error","expectation_skip","expectation_warning")),x$results)
    if(length(issues))list(file=x$file,test=x$test,conditions=lapply(issues,function(v)
        list(type=class(v)[1],message=conditionMessage(v)))) else NULL
})
out<-list(version=as.character(packageVersion("AllelicSeries")),cases=nrow(tests),tests=tests,
          diagnostics=Filter(Negate(is.null),conditions),
          totals=lapply(tests[intersect(c("nb","failed","skipped","error","warning","passed"),names(tests))],sum))
writeLines(jsonlite::toJSON(out,pretty=TRUE,auto_unbox=TRUE,na="null"),args[2])
