# Compare all ordinary original function syntax without changing any namespace.
original_namespace_guard<-function(archives,temporary.root){
 out<-tempfile("original-mungesumstats-source-",tmpdir=temporary.root);dir.create(out);rows<-list();definitions<-list()
 stopifnot(identical(names(archives),"mungesumstats"))
 untar(archives$mungesumstats,exdir=out)
 for(path in list.files(file.path(out,"MungeSumstats","R"),pattern="\\.[Rr]$",full.names=TRUE))for(expr in parse(path,keep.source=FALSE)){
  if(is.call(expr)&&identical(expr[[1L]],as.name("<-"))&&length(expr)==3L&&is.symbol(expr[[2L]])&&is.call(expr[[3L]])&&identical(expr[[3L]][[1L]],as.name("function")))definitions[[as.character(expr[[2L]])]]<-expr[[3L]]
 }
 for(name in names(definitions)){
  wanted<-definitions[[name]];actual<-get(name,asNamespace("MungeSumstats"),inherits=FALSE)
  matches<-identical(formals(actual),wanted[[2L]])&&identical(body(actual),wanted[[3L]])
  rows[[name]]<-list(matches_original=matches,original_syntax=paste(deparse(wanted,width.cutoff=500L),collapse="\n"),installed_syntax=paste(deparse(as.call(list(as.name("function"),formals(actual),body(actual))),width.cutoff=500L),collapse="\n"))
 }
 stopifnot(length(rows)>100L,all(vapply(rows,function(x)x$matches_original,logical(1))))
 list(status="PASS_ALL_ORIGINAL_MUNGESUMSTATS_FUNCTIONS",ordinary_function_count=length(rows),rows=rows,no_original_namespace_modified=TRUE)
}
