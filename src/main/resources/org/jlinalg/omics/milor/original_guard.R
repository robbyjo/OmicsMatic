# Project verifier of unchanged GPL3 Milo source; does not modify its namespace.
original_namespace_guard<-function(archive,edition,temporary.root){
    stopifnot(as.character(packageVersion("miloR"))==edition)
    root<-tempfile("original-milo-source-",tmpdir=temporary.root);dir.create(root);untar(archive,exdir=root)
    functions<-list()
    for(path in list.files(file.path(root,"miloR","R"),pattern="\\.R$",full.names=TRUE))for(expr in parse(path,keep.source=FALSE)){
        if(is.call(expr)&&identical(expr[[1L]],as.name("<-"))&&length(expr)==3L&&is.symbol(expr[[2L]])&&is.call(expr[[3L]])&&identical(expr[[3L]][[1L]],as.name("function"))){
            name<-as.character(expr[[2L]]);fn<-get(name,envir=asNamespace("miloR"),inherits=FALSE);wanted<-expr[[3L]]
            stopifnot(identical(formals(fn),as.pairlist(wanted[[2L]])),identical(body(fn),wanted[[3L]]))
            syntax<-paste(c(deparse(formals(fn),width.cutoff=500L),deparse(body(fn),width.cutoff=500L)),collapse="\n")
            functions[[name]]<-digest::digest(charToRaw(syntax),algo="sha256",serialize=FALSE)
        }
    }
    stopifnot(length(functions)==if(edition=="1.8.1")48L else 61L)
    list(status="PASS_ALL_ORIGINAL_ORDINARY_FUNCTION_FORMALS_AND_AST",edition=edition,functions=functions,
        complete_original_archive_sha256=digest::digest(archive,algo="sha256",file=TRUE,serialize=FALSE),original_source_patches=FALSE,
        identity_scope="Original ordinary function formals/AST plus canonical deparsed syntax; not serialized R object identity or an independent S4/native-code reconstruction.")
}
