# SPDX-License-Identifier: GPL-3.0-or-later
# P234 individual-level comparison. Reuse the closed edition and all original function guards.
options(stringsAsFactors = FALSE, warn = 1)
messages <- character()
unavailable <- function(message) stop(structure(list(message = message, call = NULL),
                                               class = c("unavailable", "error", "condition")))

# Simple literal UTF-8 transport, with no header repair, quoting or type inference.
read_rows <- function(path) {
    # A NUL can silently truncate the last field into another valid number.
    input <- file(path, "rb")
    on.exit(close(input))
    repeat {
        block <- readBin(input, "raw", n=1048576L)
        if (!length(block)) break
        if (any(block == as.raw(0))) stop("Embedded NUL byte in TSV. Restore the input file.")
    }
    seek(input, where=0, origin="start")
    text <- readLines(input, encoding="UTF-8", warn=FALSE)
    if (!length(text) || any(!nzchar(text)) || any(endsWith(text, "\t")) ||
        any(grepl("\uFFFD", text, fixed=TRUE))) stop("Missing or malformed UTF-8 input fields")
    fields <- strsplit(text, "\t", fixed=TRUE)
    n <- length(fields[[1]])
    if (length(text) < 2L || any(lengths(fields) != n)) stop("Inconsistent or empty TSV")
    x <- matrix(unlist(fields[-1L], use.names=FALSE), ncol=n, byrow=TRUE)
    colnames(x) <- fields[[1]]
    x
}
ids <- function(x) {
    if (anyDuplicated(x) || any(!nzchar(x)) || any(trimws(x) != x) ||
        any(toupper(x) %in% c(".", "NA", "NAN")) || any(grepl("[[:cntrl:]]", x)))
        stop("Require distinct, nonempty sample and variant IDs without surrounding spaces")
    x
}
main <- function() {
 paths<-readLines('runtime-paths.txt',encoding='UTF-8',warn=FALSE)
 .libPaths(c(normalizePath(paths,mustWork=TRUE),.Library),include.site=FALSE)
 if(!requireNamespace('jsonlite',quietly=TRUE))unavailable('Exact private jsonlite dependency is unavailable')
 p<-jsonlite::fromJSON('parameters.json',simplifyVector=FALSE)
 profiles<-jsonlite::fromJSON('../source/reference/SOURCE-PROFILE.json',simplifyVector=FALSE)
 profile<-profiles$profiles[[p$profile]]
 if(is.null(profile))stop('Unknown captured source profile')
 if(as.character(getRversion())!=profile$R_version)unavailable(paste('Need exact R',profile$R_version,'for',p$profile))
 for(name in names(profile$required_packages)){
  if(!requireNamespace(name,quietly=TRUE))unavailable(paste('Required private package unavailable:',name))
  if(as.character(packageVersion(name))!=profile$required_packages[[name]])unavailable(paste('Need exact',name,profile$required_packages[[name]],'for',p$profile))
 }
 for(name in unlist(profile$absent_optional_packages))if(requireNamespace(name,quietly=TRUE))unavailable(paste('Optional backend changes this qualified base profile:',name,'must be absent in the declared isolated runtime'))
 if(!p$model %in% unlist(profile$supported_models))stop('Model is unsupported by this exact edition')
 if(!nzchar(Sys.setlocale('LC_CTYPE',if(.Platform$OS.type=='windows')'English_United States.utf8' else 'C.UTF-8')))stop('Required UTF-8 identity locale unavailable')
 Sys.setlocale('LC_COLLATE','C');Sys.setlocale('LC_NUMERIC','C')
 ns<-asNamespace('susieR');original<-new.env(parent=ns)
 for(file in sort(list.files(file.path('../source/reference',profile$source_directory,'R'),full.names=TRUE,pattern='\\.[Rr]$'))){
  for(expr in parse(file,keep.source=FALSE))if(is.call(expr)&&as.character(expr[[1]]) %in% c('<-','=')&&
    is.symbol(expr[[2]])&&is.call(expr[[3]])&&identical(expr[[3]][[1]],as.name('function')))eval(expr,original)
 }
 guards<-unlist(profile$guarded_functions);if(!identical(sort(ls(original,all.names=TRUE)),guards))stop('Original function inventory differs')
 guard<-function(){for(name in guards){a<-get(name,original,inherits=FALSE);b<-get(name,ns,inherits=FALSE)
   if(!identical(body(a),body(b))||!identical(formals(a),formals(b)))stop(paste('Installed original function body/formals changed:',name))};TRUE}
 guard()

    versions <- lapply(names(profile$required_packages), function(n) as.character(packageVersion(n)))
    names(versions) <- names(profile$required_packages)
    jsonlite::write_json(list(profile=p$profile, packages=versions, guarded_functions=as.list(guards),
                              source_bodies_formals_equal=TRUE, R_version=as.character(getRversion())),
                         "runtime.json", auto_unbox=TRUE, pretty=TRUE)
    jobs <- read_rows("jobs.tsv")
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(p$seed)
    sets <- file("sets.tsv", "wt", encoding="UTF-8")
    pip <- file("pip.tsv", "wt", encoding="UTF-8")
    fits <- file("fits.tsv", "wt", encoding="UTF-8")
    on.exit({close(sets); close(pip); close(fits)})
    writeLines("arm\ttype\tphenotype_id\tcs_id\tvariant_id\tpip",sets)
    writeLines("arm\ttype\tphenotype_id\tvariant_id\tpip",pip)
    writeLines("arm\ttype\tphenotype_id\tsamples\tvariants\titerations\tcredible_sets",fits)
    last <- NULL
    for (k in seq_len(nrow(jobs))) {
        job <- jobs[k, ]
        if (!identical(last, job[["design"]])) {
            last <- job[["design"]]
            design <- read_rows(last)
            if (colnames(design)[1] != "sample_id" || ncol(design) < 3L)
                stop("Expected sample_id and at least two SNP columns")
            samples <- ids(design[,1])
            variants <- ids(colnames(design)[-1])
            X <- design[,-1,drop=FALSE]
            rm(design)
            storage.mode(X) <- "double"
            if (any(!is.finite(X)) || any(apply(X, 2, var) <= 0))
                stop("Provide a finite nonconstant design for each selected SNP")
        }
        ytab <- read_rows(job[["phenotype"]])
        if (!identical(colnames(ytab),c("sample_id","value")) || !identical(ytab[,1],samples))
            stop(paste("Check sample IDs, order and phenotype columns at",job[["phenotype_id"]]))
        y <- as.numeric(ytab[,2])
        if (any(!is.finite(y)) || var(y) <= 0) stop("Provide nonconstant finite phenotypes")
        index <- as.integer(strsplit(job[["order"]], ",", fixed=TRUE)[[1]])
        if (!identical(sort(index),seq_along(y))) stop("Invalid genotype permutation")
        for (arm in c("original","shuffled")) {
            label <- paste(arm,job[["type"]],job[["phenotype_id"]],sep="\t")
            x <- if (arm=="original") X else X[index,,drop=FALSE]
            fit <- susieR::susie(x,y,L=10,coverage=.95,min_abs_corr=.5)
            if (!isTRUE(fit$converged)) stop(paste("SuSiE did not converge for",label))
            if (length(fit$pip)!=length(variants) || any(!is.finite(fit$pip)) ||
                any(fit$pip < 0 | fit$pip > 1)) stop("Invalid PIPs")
            probs <- sprintf("%.17g",fit$pip)
            writeLines(paste(label,variants,probs,sep="\t"),pip,useBytes=TRUE)
            cs <- fit$sets$cs
            if (length(cs)) {
                if (length(names(cs))!=length(cs)) stop("Missing credible set identifiers")
                ids(names(cs))
                for (key in names(cs)) {
                    m <- cs[[key]]
                    if (!length(m) || anyDuplicated(m) || !all(m %in% seq_along(variants)))
                        stop("Invalid credible set membership")
                    writeLines(paste(label,key,variants[m],probs[m],sep="\t"),sets,useBytes=TRUE)
                }
            }
            writeLines(paste(label,nrow(x),ncol(x),fit$niter,length(cs),sep="\t"),fits,useBytes=TRUE)
        }
    }
    guard()
}
state <- "completed-with-warnings"
detail <- "Check sample alignment and supplied cluster windows"
code <- tryCatch(withCallingHandlers({main();0L},warning=function(w) {
    messages <<- c(messages,conditionMessage(w))
    invokeRestart("muffleWarning")
}),error=function(e) {
    detail <<- conditionMessage(e)
    if (inherits(e,"unavailable")) 3L else 2L
})
if (code==3L) state <- "SKIP3_DEPENDENCY_UNAVAILABLE"
if (code==2L) state <- "FAIL2_NO_COMPLETE_RESULT"
writeLines(messages,"warnings.txt",useBytes=TRUE)
writeLines(c("status\tdetail\trequired_action",paste(state,gsub("[\t\r\n]+"," ",detail),
           "Check the pinned runtime and data, then retry in a new directory",sep="\t")), "worker-status.tsv")
quit(save="no",status=code)
