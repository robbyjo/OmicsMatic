# Independent source oracle. All posterior quantities are returned by original ashr 2.2-63.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
inputs <- normalizePath(args[1])
output <- args[2]
stopifnot(dir.create(output, recursive = TRUE))
library(ashr)
stopifnot(packageVersion("ashr") == "2.2.63")

write_table <- function(x, file) {
    for (k in names(x)) {
        if (is.numeric(x[[k]])) {
            v <- x[[k]]
            x[[k]] <- ifelse(is.nan(v), "NaN", ifelse(is.na(v), "NA", sprintf("%.17g", v)))
        }
    }
    write.table(x, file, row.names = FALSE, quote = FALSE, sep = "\t", na = "NA")
}

read_input <- function(name) {
    read.delim(file.path(inputs, paste0(name, ".tsv")), check.names = FALSE,
               stringsAsFactors = FALSE, colClasses = c("character","numeric","numeric"))
}

# Reuse the original example's paired standard errors, keeping the first 72 real
# RNA-seq gene estimates for broad mixture/likelihood tests.
panel <- head(read_input("pasilla-finite"), 72L)
write_table(panel, file.path(output,"panel.tsv"))
missing <- data.frame(id=paste0("boundary",1:7), betahat=c(-2,-1,0,1,3,NA,0), sebetahat=c(.4,1,1,.3,.5,1,NA))
write_table(missing,file.path(output,"missing.tsv"))
zero <- data.frame(id=c("zero","noisy"),betahat=c(0,1),sebetahat=c(0,1))
write_table(zero,file.path(output,"zero.tsv"))

fit_case <- function(name, observations, input_name, parameters = list(), ci = TRUE, ci_fail = FALSE) {
    folder <- file.path(output,name)
    stopifnot(dir.create(folder))
    captured <- character()
    condition <- function(e) { captured <<- c(captured,conditionMessage(e)); invokeRestart("muffleWarning") }
    raw <- c(list(betahat=observations$betahat,sebetahat=observations$sebetahat),parameters)
    fit <- withCallingHandlers(do.call(ashr::ash, raw), warning=condition)
    saveRDS(fit,file.path(folder,"fit.rds"))
    write_table(data.frame(id=observations$id, fit$result),file.path(folder,"results.tsv"))
    prior <- fit$fitted_g
    mix <- data.frame(component=seq_along(prior$pi), weight=prior$pi)
    for (field in intersect(c("mean","sd","a","b"),names(prior))) mix[[field]] <- prior[[field]]
    write_table(mix,file.path(folder,"prior.tsv"))
    weights <- as.data.frame(t(comp_postprob(prior, fit$data)))
    names(weights) <- paste0("component",seq_len(ncol(weights)))
    write_table(data.frame(id=observations$id, weights,check.names=FALSE),file.path(folder,"weights.tsv"))
    if (ci) {
        bounds <- tryCatch(withCallingHandlers(ashci(fit,level=.95),warning=condition),error=identity)
        if (inherits(bounds,"error")) {
            if (!ci_fail) stop(bounds)
            writeLines(conditionMessage(bounds),file.path(folder,"interval-error.txt"))
        } else {
            stopifnot(!ci_fail)
            write_table(data.frame(id=observations$id,lower=bounds[,1],upper=bounds[,2]),file.path(folder,"intervals.tsv"))
        }
    }
    writeLines(unique(captured),file.path(folder,"warnings.txt"))
    manifest <- list(name=name,input=input_name,n=nrow(observations),components=length(prior$pi),
                     family=class(prior),loglik=unname(fit$loglik),logLR=unname(fit$logLR),
                     options=parameters[!names(parameters) %in% "g"],warn_count=length(captured),ci=ci,
                     interval_error=ci_fail)
    writeLines(jsonlite::toJSON(manifest,auto_unbox=TRUE,digits=17,null="null",na="string",pretty=TRUE),file.path(folder,"case.json"))
    message("Validated ",name)
    invisible(fit)
}

vignette <- readRDS(file.path(inputs,"vignette-fit.rds"))
for (name in c("spiky","bignormal")) {
    key <- paste0("vignette-",name)
    d <- read_input(key)
    fit <- fit_case(key,d,key)
    stopifnot(identical(fit$fitted_g, vignette[[name]]$fitted_g), identical(fit$result, vignette[[name]]$result))
    fit_case(paste0(key,"-normal"),d,key,list(mixcompdist="normal"))
}
d <- read_input("pasilla")
fit <- fit_case("pasilla-deseq2",d,"pasilla",list(mixcompdist="normal",method="shrink"),ci=FALSE)
deseq <- readRDS(file.path(inputs,"pasilla-deseq2-comparator.rds"))
stopifnot(identical(d$id,deseq$id), identical(as.numeric(deseq$PosteriorMean),as.numeric(fit$result$PosteriorMean)),
          identical(as.numeric(deseq$PosteriorSD),as.numeric(fit$result$PosteriorSD)))
fit_case("pasilla-finite",read_input("pasilla-finite"),"pasilla-finite",ci=FALSE)
for (family in c("halfuniform","+uniform","-uniform","halfnormal")) {
    label <- switch(family,"+uniform"="positive-uniform","-uniform"="negative-uniform",family)
    fit_case(label,panel,"panel",list(mixcompdist=family))
}
fit_case("student",panel,"panel",list(mixcompdist="uniform",df=4))
fit_case("mixem",panel,"panel",list(mixcompdist="normal",mixsd=c(.25,.5,1,2),optmethod="mixEM"))

fixed <- normalmix(c(.25,.40,.35),c(0,0,0),c(0,.5,2))
fit_case("fixed-normal",panel,"panel",list(mixcompdist="normal",g=fixed,fixg=TRUE))
fixed_uniform <- unimix(c(.3,.4,.3),c(0,-1,-2),c(0,.5,2))
fit_case("fixed-uniform",panel,"panel",list(g=fixed_uniform,fixg=TRUE))
fit_case("missing",missing,"missing",ci=TRUE,ci_fail=TRUE)
fit_case("zero-se",zero,"zero",ci=FALSE)
writeLines("PASS",file.path(output,"COMPLETE"))
