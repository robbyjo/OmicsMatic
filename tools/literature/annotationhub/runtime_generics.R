# Isolate tracing from uninstrumented source comparisons.
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(AnnotationHub))
suppressPackageStartupMessages(library(ensembldb))
stopifnot(length(a)==2L,as.character(packageVersion("AnnotationHub"))=="2.18.0")
ns <- asNamespace("AnnotationHub")
generic <- get("sort",envir=ns)
stopifnot(identical(generic@package,"BiocGenerics"))
observations <- new.env()
observations$rows <- list()
record <- quote({
 stack <- vapply(tail(sys.calls(),15L),function(z) paste(deparse(z[[1L]]),collapse=""),character(1))
 .GlobalEnv$observations$rows <- c(.GlobalEnv$observations$rows,list(list(
   call="sort",input_type=typeof(x),input_length=length(x),in_uid0=(".uid0" %in% stack),
   in_db_uid0=(".db_uid0" %in% stack),stack=stack)))
})
trace("sort",where=ns,tracer=record,print=FALSE)
hub <- AnnotationHub(cache=normalizePath(a[1]),localHub=TRUE)
result <- query(hub,c("Ensembl 99 EnsDb","Homo sapiens"))
ed <- result[[1L]]
mapping <- transcripts(ed,return.type="DataFrame")[,c(9,7)]
untrace("sort",where=ns)
g <- methods::getGeneric("organism",where=asNamespace("BiocGenerics"))
method <- methods::selectMethod("organism",class(ed)[1],fdef=g)
stopifnot(identical(names(result),"AH78783"),nrow(mapping)==250641L,length(observations$rows)==2L)
receipt <- list(status="PASS",source="Original P227 calls instrumented in an independent process",
 release=as.character(packageVersion("BiocGenerics")),hub=as.character(packageVersion("AnnotationHub")),
 generic_owner=generic@package,calls=observations$rows,verified_rows=nrow(mapping),
 author_projection=names(mapping),extra_organism_check=list(value=BiocGenerics::organism(ed),
 generic_package=g@package,method_package=environmentName(environment(method)),signature=class(ed)[1]))
jsonlite::write_json(receipt,a[2],pretty=TRUE,auto_unbox=TRUE)
