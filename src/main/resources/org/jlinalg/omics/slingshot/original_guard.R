# Verify unchanged original ordinary, S4 and table-function syntax; no namespace mutation.
original_namespace_guard<-function(archives,temporary.root){
out<-tempfile("original-slingshot-source-",tmpdir=temporary.root);dir.create(out)
arg<-function(call,name,index){n<-names(call);if(!is.null(n)&&name%in%n)call[[which(n==name)]]else call[[index]]}
ordinary<-function(expr)is.call(expr)&&identical(expr[[1L]],as.name("<-"))&&length(expr)==3L&&is.symbol(expr[[2L]])&&is.call(expr[[3L]])&&identical(expr[[3L]][[1L]],as.name("function"))
same<-function(fn,wanted){
    actual<-if(is.function(fn))as.call(list(as.name("function"),formals(fn),body(fn)))else fn
    direct<-identical(actual[[2L]],wanted[[2L]])&&identical(actual[[3L]],wanted[[3L]])
    wrapped<-FALSE;body<-actual[[3L]];delegate<-NULL
    if(!direct&&is.call(body)&&identical(body[[1L]],as.name("{"))&&length(body)==3L){
        local<-body[[2L]];delegate<-body[[3L]]
        if(is.call(local)&&identical(local[[1L]],as.name("<-"))&&identical(local[[2L]],as.name(".local"))){
            rhs<-local[[3L]]
            if(is.function(rhs))rhs<-as.call(list(as.name("function"),formals(rhs),body(rhs)))
            if(is.call(rhs)&&identical(rhs[[1L]],as.name("function"))&&is.call(delegate)&&identical(delegate[[1L]],as.name(".local"))){
                arguments<-as.list(delegate)[-1L]
                pure.forwarding<-all(vapply(arguments,is.symbol,logical(1)))&&all(vapply(arguments,as.character,character(1))%in%names(actual[[2L]]))
                wrapped<-pure.forwarding&&identical(rhs[[2L]],wanted[[2L]])&&identical(rhs[[3L]],wanted[[3L]])
            }
        }
    }
    list(matches_original=direct||wrapped,direct=direct,ordinary_R_S4_local_wrapper=wrapped,wrapper_delegate=if(is.null(delegate))NULL else paste(deparse(delegate),collapse="\n"),
        original_syntax=paste(deparse(wanted,width.cutoff=500L),collapse="\n"),installed_syntax=paste(deparse(actual,width.cutoff=500L),collapse="\n"))
}
packages<-list()
for(package in names(archives)){
    root<-file.path(out,package);dir.create(root);untar(archives[[package]],exdir=root);ns<-asNamespace(package);exprs<-list();defs<-list()
    for(path in list.files(file.path(root,package,"R"),pattern="\\.[Rr]$",full.names=TRUE))for(expr in parse(path,keep.source=FALSE)){
        exprs[[length(exprs)+1L]]<-expr
        if(ordinary(expr))defs[[as.character(expr[[2L]])]]<-expr[[3L]]
    }
    rows<-list()
    if(package=="princurve"){
        expected.initializer<-parse(text="formals(principal_curve)$smoother <- names(smoother_functions)",keep.source=FALSE)[[1L]]
        stopifnot(any(vapply(exprs,function(x)identical(x,expected.initializer),logical(1))))
        declaration<-Filter(function(x)is.call(x)&&identical(x[[1L]],as.name("<-"))&&identical(x[[2L]],as.name("smoother_functions")),exprs)
        stopifnot(length(declaration)==1L,identical(declaration[[1L]][[3L]][[1L]],as.name("list")))
        table<-as.list(declaration[[1L]][[3L]])[-1L];installed<-get("smoother_functions",ns,inherits=FALSE)
        stopifnot(identical(names(table),names(installed)))
        for(n in names(table))rows[[length(rows)+1L]]<-c(list(kind="ORIGINAL_FUNCTION_TABLE_MEMBER",name=paste0("smoother_functions$",n)),same(installed[[n]],table[[n]]))
        # This is the exact original top-level initializer, not an agent patch.
        defs$principal_curve[[2L]]$smoother<-names(table)
    }
    for(name in names(defs))rows[[length(rows)+1L]]<-c(list(kind="ORDINARY_FUNCTION",name=name),same(get(name,ns,inherits=FALSE),defs[[name]]))
    for(expr in exprs){
        if(!is.call(expr))next;operation<-as.character(expr[[1L]])[1L]
        if(!operation%in%c("setMethod","setGeneric","setAs"))next
        if(operation=="setAs"){
            from<-eval(arg(expr,"from",2L),ns);to<-eval(arg(expr,"to",3L),ns);name<-"coerce";signature<-c(from,to);wanted<-arg(expr,"def",4L)
        }else{
            name<-eval(arg(expr,"f",2L),ns)
            if(operation=="setGeneric"){
                wanted<-arg(expr,"def",3L);actual<-methods::getGeneric(name,where=ns)
                if(is.call(wanted)&&identical(wanted[[1L]],as.name("function")))rows[[length(rows)+1L]]<-c(list(kind=operation,name=name),same(actual,wanted))
                next
            }
            signature<-eval(arg(expr,"signature",3L),ns);wanted<-arg(expr,"definition",4L)
        }
        if(is.symbol(wanted))wanted<-defs[[as.character(wanted)]]
        if(is.null(wanted))stop("Original source definition unavailable for ",package,"::",name)
        actual<-methods::getMethod(name,signature=signature,where=ns)
        rows[[length(rows)+1L]]<-c(list(kind=operation,name=name,signature=I(signature)),same(actual,wanted))
    }
    packages[[package]]<-list(version=as.character(packageVersion(package)),archive_sha256=digest::digest(archives[[package]],file=TRUE,algo="sha256",serialize=FALSE),rows=rows,all_original_definitions_match=all(vapply(rows,function(x)x$matches_original,logical(1))))
}

stopifnot(identical(vapply(packages,function(x)length(x$rows),integer(1)),c(slingshot=103L,TrajectoryUtils=37L,princurve=17L)),all(vapply(packages,function(x)x$all_original_definitions_match,logical(1))))
list(status="PASS_ALL_ORIGINAL_157_DEFINITIONS",packages=packages,no_original_namespace_modified=TRUE)
}
