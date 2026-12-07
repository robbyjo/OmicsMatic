# Execute CRAN's test_check namespace and original helper setup on the rebuilt package.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, dir.exists(args[1]))
library(ashr)
library(testthat)
Sys.setenv(NOT_CRAN="false", TESTTHAT_IS_CHECKING="true")
set.seed(244)
scope <- normalizePath(args[1])
report <- testthat::test_dir(scope, package="ashr",load_package="installed",
                             reporter=testthat::SilentReporter$new(),
                             stop_on_failure=FALSE,stop_on_warning=FALSE)
d <- as.data.frame(report)
tests <- d[intersect(c("file","context","test","nb","failed","skipped","error","warning","passed"),names(d))]
details <- lapply(report,function(t) {
    bad <- Filter(function(x) inherits(x,c("expectation_failure","expectation_error","expectation_skip","expectation_warning")),t$results)
    if(length(bad)) list(file=t$file,test=t$test,conditions=lapply(bad, function(y) list(type=class(y)[1],message=conditionMessage(y)))) else NULL
})
result <- list(package=as.character(packageVersion("ashr")),package_path=find.package("ashr"),
               tests=tests,details=Filter(Negate(is.null),details),
               totals=lapply(tests[intersect(c("nb","failed","skipped","error","warning","passed"),names(tests))],sum),
               CRAN_environment=TRUE)
writeLines(jsonlite::toJSON(result,pretty=TRUE,auto_unbox=TRUE,na="null"),args[2])
