# Compare archived source-level gene q-value implementations and run published constructor regression tests.
args<-commandArgs(TRUE);stopifnot(length(args)==2L)
root<-normalizePath(args[1L]);suppressPackageStartupMessages(library(DEXSeq))
stopifnot(packageVersion("DEXSeq")=="1.58.0",as.character(packageVersion("pasilla"))=="1.40.0")
old<-function(v)DEXSeq::perGeneQValue(v)
current<-new.env(parent=asNamespace("DEXSeq"))
sys.source(file.path(root,"src/DEXSeq_1.60.0/DEXSeq/R/perGeneQValue.R"),envir=current)
paths<-list.files(file.path(root,"direct"),pattern="^results.rds$",recursive=TRUE,full.names=TRUE)
if(length(paths)!=10L)stop("Expected ten direct study/model returns")
checks<-lapply(paths,function(path){
    v<-readRDS(path);a<-old(v);b<-current$perGeneQValue(v)
    stopifnot(identical(a,b));list(model=substring(path,nchar(file.path(root,"direct"))+2L),genes=length(a),exact=TRUE)
})
suppressPackageStartupMessages(library(testthat))
f<-file.path(root,"src/DEXSeq_1.58.0/DEXSeq/tests/testthat/test_ddsconstructor.R")
o<-as.data.frame(testthat::test_file(f,package="DEXSeq",reporter=testthat::SilentReporter$new(),stop_on_failure=FALSE))
stopifnot(sum(o$failed)==0,!any(o$error),!any(o$skipped))
writeLines(jsonlite::toJSON(list(status="PASS",original_constructor_assertions_passed=sum(o$passed),constructor_test_warnings=sum(o$warning),
  constructor_warning_text=unique(unlist(lapply(o$result,function(entries)vapply(Filter(function(e)inherits(e,"expectation_warning"),entries),conditionMessage,character(1L))))),
  source_gene_qvalue_comparisons=checks,exact_qvalues=sum(vapply(checks,function(z)as.numeric(z$genes),0.0)),
  comparator_release="1.60.0",qualified_release="1.58.0",scope="The newer perGeneQValue source was called on saved original 1.58.0 result objects."),pretty=TRUE,auto_unbox=TRUE),args[2])
