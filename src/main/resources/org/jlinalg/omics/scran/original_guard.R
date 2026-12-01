# Derive the effective generic body by the pinned R methods registration rule.
# This calls a pure syntax classifier; it does not call setGeneric, register a
# method, or change any installed namespace or generic cache.
original_effective_generic <- function(name,definition) {
    standard <- substitute(standardGeneric(NAME),list(NAME=name))
    classify <- get(".NonstandardGenericTest",asNamespace("methods"),inherits=FALSE)
    mode <- classify(definition[[3L]],name,standard)
    stopifnot(is.logical(mode),length(mode)==1L)
    effective <- definition
    if(is.na(mode))effective[[3L]] <- standard
    list(definition=effective,generated_standard_dispatch=is.na(mode),
         declared_definition=definition)
}

# Compare the complete original package's ordinary/effective S4 definitions.
original_namespace_guard <- function(archive, temporary.root, edition) {
    extracted <- tempfile("original-scran-source-", tmpdir=temporary.root)
    stopifnot(dir.create(extracted))
    untar(archive, exdir=extracted)
    roots <- list.dirs(extracted,recursive=FALSE,full.names=TRUE)
    stopifnot(length(roots)==1L)
    description <- read.dcf(file.path(roots,"DESCRIPTION"))
    stopifnot(description[1L,"Package"]=="scran",
              description[1L,"Version"]==edition,
              as.character(packageVersion("scran"))==edition)
    definitions <- list()
    declarations <- list()
    for(path in list.files(file.path(roots,"R"),pattern="\\.[Rr]$",full.names=TRUE)) {
        for(expr in parse(path,keep.source=FALSE)) {
            if(is.call(expr) && as.character(expr[[1L]])[1L] %in%
               c("setGeneric","setMethod","setAs")) declarations[[length(declarations)+1L]] <- expr
            if(is.call(expr) && identical(expr[[1L]],as.name("<-")) &&
               length(expr)==3L && is.symbol(expr[[2L]]) &&
               is.call(expr[[3L]]) && identical(expr[[3L]][[1L]],as.name("function"))) {
                name <- as.character(expr[[2L]])
                stopifnot(is.null(definitions[[name]]))
                definitions[[name]] <- expr[[3L]]
            }
        }
    }
    stopifnot(length(definitions)>0L)
    ns <- asNamespace("scran")
    arg <- function(call,name,index) {
        n <- names(call)
        if(!is.null(n) && name %in% n) call[[which(n==name)]] else call[[index]]
    }
    same <- function(actual,wanted) {
        syntax <- if(is.function(actual))
            as.call(list(as.name("function"),formals(actual),body(actual))) else actual
        direct <- identical(syntax[[2L]],wanted[[2L]]) &&
                  identical(syntax[[3L]],wanted[[3L]])
        wrapper <- FALSE
        body <- syntax[[3L]]
        if(!direct && is.call(body) && identical(body[[1L]],as.name("{")) && length(body)==3L) {
            local <- body[[2L]]; delegate <- body[[3L]]
            if(is.call(local) && identical(local[[1L]],as.name("<-")) &&
               identical(local[[2L]],as.name(".local"))) {
                rhs <- local[[3L]]
                if(is.function(rhs)) rhs <- as.call(list(as.name("function"),formals(rhs),body(rhs)))
                if(is.call(rhs) && identical(rhs[[1L]],as.name("function")) &&
                   is.call(delegate) && identical(delegate[[1L]],as.name(".local"))) {
                    forwarded <- as.list(delegate)[-1L]
                    pure <- all(vapply(forwarded,is.symbol,logical(1))) &&
                        all(vapply(forwarded,as.character,character(1)) %in% names(syntax[[2L]]))
                    wrapper <- pure && identical(rhs[[2L]],wanted[[2L]]) &&
                                       identical(rhs[[3L]],wanted[[3L]])
                }
            }
        }
        list(matches_original=direct||wrapper,direct=direct,
             ordinary_R_S4_local_wrapper=wrapper,
             original_syntax=paste(deparse(wanted,width.cutoff=500L),collapse="\n"),
             installed_syntax=paste(deparse(syntax,width.cutoff=500L),collapse="\n"))
    }
    generic.names <- vapply(Filter(function(x)identical(x[[1L]],as.name("setGeneric")),
                                   declarations),function(x)eval(arg(x,"name",2L),ns),character(1))
    owned <- Filter(function(n) {
        value <- get(n,ns,inherits=FALSE)
        is.function(value) && identical(environment(value),ns)
    },ls(ns,all.names=TRUE))
    # S4 generic closures have a methods dispatch environment, not the package
    # namespace. Verify those and their methods separately below, without
    # classifying them as ordinary functions owned by this namespace.
    expected.owned <- names(definitions)
    population <- list(installed=sort(owned),original=sort(expected.owned),
                       extra=setdiff(owned,expected.owned),missing=setdiff(expected.owned,owned),
                       separately_checked_generics=I(generic.names))
    jsonlite::write_json(population,file.path(temporary.root,"namespace-population.json"),
                         auto_unbox=TRUE,pretty=TRUE)
    stopifnot(setequal(owned,expected.owned))
    rows <- lapply(names(definitions),function(name) {
        wanted <- definitions[[name]]
        actual <- get(name,ns,inherits=FALSE)
        c(list(kind="ORDINARY_FUNCTION",name=name),same(actual,wanted))
    })
    # Upstream declares buildKNNGraph,SingleCellExperiment twice. R retains
    # the final method for that selector. Compare that final original method;
    # retain the overwritten declaration as source history, without expecting
    # the live namespace to contain two implementations of the same selector.
    selectors <- vapply(declarations,function(expr) {
        op <- as.character(expr[[1L]])
        if(op=="setGeneric") paste0(op,":",eval(arg(expr,"name",2L),ns))
        else if(op=="setMethod") paste(op,eval(arg(expr,"f",2L),ns),
            paste(eval(arg(expr,"signature",3L),ns),collapse=","),sep=":")
        else stop("Unqualified original declaration: ",op)
    },character(1))
    retained <- !duplicated(selectors,fromLast=TRUE)
    jsonlite::write_json(list(selectors=I(selectors),
        retained_final_original_declaration=I(retained),
        overwritten_original_declarations=I(which(!retained))),
        file.path(temporary.root,"original-declaration-history.json"),
        auto_unbox=TRUE,pretty=TRUE)
    for(expr in declarations[retained]) {
        operation <- as.character(expr[[1L]])
        if(operation=="setGeneric") {
            name <- eval(arg(expr,"name",2L),ns)
            wanted <- arg(expr,"def",3L)
            actual <- methods::getGeneric(name,where=ns)
            expected <- original_effective_generic(name,wanted)
            rows[[length(rows)+1L]] <- c(list(kind=operation,name=name,
                R_methods_generated_standard_dispatch=expected$generated_standard_dispatch,
                source_declared_syntax=paste(deparse(expected$declared_definition,
                    width.cutoff=500L),collapse="\n")),same(actual,expected$definition))
        } else if(operation=="setMethod") {
            name <- eval(arg(expr,"f",2L),ns)
            signature <- eval(arg(expr,"signature",3L),ns)
            wanted <- arg(expr,"definition",4L)
            if(is.symbol(wanted)) wanted <- definitions[[as.character(wanted)]]
            stopifnot(!is.null(wanted))
            actual <- methods::getMethod(name,signature=signature,where=ns)
            rows[[length(rows)+1L]] <- c(list(kind=operation,name=name,signature=I(signature)),same(actual,wanted))
        } else stop("Unqualified original declaration: ",operation)
    }
    result <- list(status="COMPLETE_ORIGINAL_NAMESPACE_COMPARISON",
        edition=as.character(packageVersion("scran")),functions=rows,
        function_count=length(rows),all_original_definitions_match=
            all(vapply(rows,function(x)x$matches_original,logical(1))),
        installed_owned_function_population_matches=TRUE,
        original_namespace_modified=FALSE)
    jsonlite::write_json(result,file.path(temporary.root,"original-namespace.json"),
                         auto_unbox=TRUE,pretty=TRUE)
    stopifnot(result$all_original_definitions_match)
    result
}
