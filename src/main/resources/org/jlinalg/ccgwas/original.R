# SPDX-License-Identifier: GPL-3.0-or-later
# Private installed package supplies the statistical implementation.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 6L) stop("Incomplete CC-GWAS worker arguments")
sha <- "ce9764da946189623a0164f156ad119773bc32f5"
skip <- function(message) {
    cat(message,"\n",file=stderr())
    quit(status=3L)
}
main <- function() {
    if (args[5L] != "-") {
        if (!dir.exists(args[5L])) skip("Supply --r-library with the installed CCGWAS library")
        .libPaths(c(args[5L], .libPaths()))
        if (!dir.exists(file.path(args[5L], "CCGWAS"))) skip("CCGWAS is missing from the specified --r-library")
    }
    for (pkg in c("CCGWAS", "data.table", "R.utils")) {
        if (!requireNamespace(pkg,quietly=TRUE)) skip(paste("Install",pkg,"as described in docs/literature/gwas-models/CCGWAS.md"))
    }
    desc <- packageDescription("CCGWAS")
    if (!identical(desc$Version,"0.1.0") || !identical(desc$RemoteSha,sha)) {
        skip(paste("Install the tested 0.1.0 commit with tools/literature/ccgwas_original_install.R", sha))
    }
    suppressPackageStartupMessages(library(data.table))
    suppressPackageStartupMessages(library(R.utils))
    params <- read.delim(args[3L],header=TRUE,quote="",comment.char="",check.names=FALSE,
                         colClasses="character",na.strings=NULL,strip.white=FALSE,fill=FALSE)
    if (!identical(names(params),c("parameter","value")) || anyDuplicated(params$parameter) ||
        anyNA(params) || any(!nzchar(params$parameter)) || any(!nzchar(params$value))) {
        stop("Use unique parameter/value rows beneath the parameter and value TSV headers")
    }
    required <- c("A_name","B_name","K_A1A0","K_A1A0_high","K_A1A0_low","K_B1B0","K_B1B0_high",
                  "K_B1B0_low","h2l_A1A0","h2l_B1B0","rg_A1A0_B1B0","intercept_A1A0_B1B0",
                  "m","N_A1","N_B1","N_A0","N_B0","N_overlap_A0B0")
    direct <- args[4L] != "-"
    if (direct) required <- c(required,"N_A1_inA1B1","N_B1_inA1B1","intercept_A1A0_A1B1","intercept_B1B0_A1B1")
    missing <- setdiff(required,params$parameter)
    unknown <- setdiff(params$parameter,c(required,"subtype_data"))
    if (length(missing)) stop(paste("Missing parameter(s):",paste(missing,collapse=", ")))
    if (length(unknown)) stop(paste("Unknown parameter(s) for the selected inputs:",paste(unknown,collapse=", ")))
    values <- as.list(setNames(params$value,params$parameter))
    if (!is.null(values$subtype_data)) {
        flag <- tolower(values$subtype_data)
        if (!flag %in% c("true","false")) stop("subtype_data expects true or false")
        values$subtype_data <- flag=="true"
    }
    for (key in setdiff(required,c("A_name","B_name"))) {
        x <- suppressWarnings(as.numeric(values[[key]]))
        if (!is.finite(x)) stop(paste("Expected a finite numeric value for",key))
        values[[key]] <- x
    }
    values$outcome_file <- "result"
    values$sumstats_fileA1A0 <- args[1L]
    values$sumstats_fileB1B0 <- args[2L]
    if (direct) values$sumstats_fileA1B1 <- args[4L]
    values$save.all <- identical(args[6L],"true")
    do.call(CCGWAS::CCGWAS, values)
    packages <- c("CCGWAS","data.table","R.utils")
    runtime <- c(R=as.character(getRversion()),platform=R.version$platform,
                 setNames(vapply(packages,function(p) as.character(packageVersion(p)),character(1)),packages),
                 source_commit=sha)
    write.table(data.frame(key=names(runtime),value=unname(runtime)),file="runtime.tsv",sep="\t",quote=FALSE,row.names=FALSE)
}
tryCatch(withCallingHandlers(main(),warning=function(w) {
    cat("WARNING. ",conditionMessage(w),"\n",sep="",file=stderr())
    invokeRestart("muffleWarning")
}), error=function(e) {
    cat("CCGWAS: ",conditionMessage(e),"\n",sep="",file=stderr())
    quit(status=2L)
})
