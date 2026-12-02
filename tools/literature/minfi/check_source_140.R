# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# AST comparison of selected arithmetic only; not a minfi 1.40 namespace load.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L, file.exists(args[[1]]), !file.exists(args[[2]]))
suppressPackageStartupMessages(library(minfi))
stopifnot(as.character(packageVersion("minfi"))=="1.58.0")
ns<-asNamespace("minfi")
readOriginal<-function(member) {
    extraction<-tempfile("original-minfi-");dir.create(extraction)
    on.exit(unlink(extraction,recursive=TRUE),add=TRUE)
    utils::untar(args[[1]],files=member,exdir=extraction)
    parse(file.path(extraction,member),keep.source=FALSE)
}
assignFunction<-function(expressions,name) {
    for(x in expressions) if(is.call(x)&&identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name(name)))
        return(eval(x[[3]],envir=baseenv()))
    stop(paste("Original function absent",name))
}
methodFunction<-function(expressions,name) {
    for(x in expressions) if(is.call(x)&&identical(x[[1]],as.name("setMethod"))&&identical(x[[2]],name))
        return(eval(x[[4]],envir=baseenv()))
    stop(paste("Original method absent",name))
}
unwrap<-function(fun) {
    b<-body(fun)
    if(is.call(b)&&identical(b[[1]],as.name("{"))) for(x in as.list(b)[-1L])
        if(is.call(x)&&identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name(".local")))
            return(eval(x[[3]],envir=environment(fun)))
    fun
}
same<-function(a,b) identical(formals(a),formals(b))&&identical(body(a),body(b))
records<-list();original<-readOriginal("minfi/R/utils.R")
for(name in c(".betaFromMethUnmeth","logit2","ilogit2")) {
    a<-assignFunction(original,name);b<-get(name,ns)
    records[[name]]<-list(kind="function",formals_identical=identical(formals(a),formals(b)),body_identical=identical(body(a),body(b)))
}
original<-readOriginal("minfi/R/MethylSet-class.R")
for(name in c("getBeta","getM","getCN")) {
    a<-methodFunction(original,name);b<-unwrap(getMethod(name,"MethylSet",where=ns))
    records[[paste0(name,"_MethylSet")]]<-list(kind="method",formals_identical=identical(formals(a),formals(b)),body_identical=identical(body(a),body(b)))
}
original<-readOriginal("minfi/R/RatioSet-class.R")
for(name in c("getBeta","getM")) {
    a<-methodFunction(original,name);b<-unwrap(getMethod(name,"RatioSet",where=ns))
    records[[paste0(name,"_RatioSet")]]<-list(kind="method",formals_identical=identical(formals(a),formals(b)),body_identical=identical(body(a),body(b)))
}
original<-readOriginal("minfi/R/detectionP.R")
a<-methodFunction(original,".detectionP");b<-unwrap(getMethod(".detectionP",c("matrix","matrix"),where=ns))
records[["detectionP_matrix"]]<-list(kind="method",formals_identical=identical(formals(a),formals(b)),body_identical=identical(body(a),body(b)))
result<-list(status="COMPARED_SELECTED_ORIGINAL140_AND_LOADED158_ARITHMETIC_AST",original_source="minfi1.40.0",
    actually_loaded_minfi=as.character(packageVersion("minfi")),checks=records,
    all_selected_arithmetic_bodies_identical=all(vapply(records,function(x)x$formals_identical&&x$body_identical,logical(1))),
    original140_namespace_loaded=FALSE,normalization_or_whole_package_compatibility_claimed=FALSE,whole_goal_complete=FALSE)
jsonlite::write_json(result,args[[2]],pretty=TRUE,auto_unbox=TRUE)
cat(jsonlite::toJSON(result,auto_unbox=TRUE),"\n")
