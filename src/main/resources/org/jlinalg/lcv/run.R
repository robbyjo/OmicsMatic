# SPDX-License-Identifier: GPL-3.0-or-later
# Interface to an external installation. All statistical calculations are made by RunLCV.
args <- commandArgs(trailingOnly=TRUE)
source_dir <- args[[1]]
input <- args[[2]]
out <- args[[3]]
blocks <- as.integer(args[[4]])
options(digits=17)
run <- function() {
    con <- if (grepl("\\.gz$", input, ignore.case=TRUE)) gzfile(input, "rt") else file(input, "rt")
    on.exit(close(con), add=TRUE)
    first <- sub(paste0("^",intToUtf8(65279L)), "", readLines(con,n=1))
    header <- toupper(trimws(scan(text=first,what=character(),sep="\t",quote='"',quiet=TRUE,comment.char="")))
    required <- c("CHR","BP","SNP","L2","Z1","Z2")
    if (any(!nzchar(header)) || anyDuplicated(header) || !all(required %in% header)) stop("Expected columns CHR BP SNP L2 Z1 Z2 with optional WEIGHT")
    # Character columns let base R interpret the same quoting rule for IDs and numeric values.
    classes <- ifelse(header %in% c(required,"WEIGHT"), "character", "NULL")
    x <- read.table(con, header=FALSE, col.names=header, colClasses=classes, sep="\t", quote='"', comment.char="", fill=FALSE)
    for (field in intersect(c("BP","L2","Z1","Z2","WEIGHT"),names(x))) {
        value <- suppressWarnings(as.numeric(x[[field]]))
        if (anyNA(value)) stop(paste("Missing or nonnumeric values in",field))
        x[[field]] <- value
    }
    chr <- sub("^chr", "", trimws(x$CHR), ignore.case=TRUE)
    if (anyNA(chr) || any(!grepl("^[0-9]+$",chr))) stop("Use autosomes 1 through 22")
    x$CHR <- as.integer(chr)
    x$SNP <- trimws(x$SNP)
    if (nrow(x) < blocks) stop("Supply at least as many SNPs as --blocks or reduce the number of jackknife blocks")
    if (anyNA(x) || any(x$SNP %in% c("",".")) || anyDuplicated(x$SNP)) stop("SNP identifiers must be unique and all required values must be present")
    if (any(!is.finite(as.matrix(x[setdiff(names(x), "SNP")])))) stop("Input contains a nonfinite coordinate, LD score, effect or weight")
    if (any(x$CHR != floor(x$CHR) | x$CHR < 1 | x$CHR > 22) || any(x$BP != floor(x$BP) | x$BP < 1))
        stop("Use autosomal chromosome numbers 1 through 22 and one-based integer positions")
    n <- nrow(x)
    if (any(diff(x$CHR) < 0) || any(diff(x$CHR)==0 & diff(x$BP)<0)) stop("Sort rows by numeric CHR then BP before block jackknifing")
    if ("WEIGHT" %in% names(x) && (any(x$WEIGHT < 0) || !any(x$WEIGHT > 0))) stop("WEIGHT must be nonnegative with at least one positive value")
    parameters <- list(ell=x$L2, z.1=x$Z1, z.2=x$Z2, no.blocks=blocks, ldsc.intercept=as.integer(args[[5]]=="estimated"),
        crosstrait.intercept=as.integer(args[[6]]=="estimated"), n.1=as.numeric(args[[7]]), n.2=as.numeric(args[[8]]),
        intercept.12=as.numeric(args[[9]]), sig.threshold=as.numeric(args[[10]]))
    if ("WEIGHT" %in% names(x)) parameters$weights <- x$WEIGHT
    old <- setwd(source_dir)
    on.exit(setwd(old), add=TRUE)
    source("RunLCV.R", local=.GlobalEnv)
    fit <- do.call(RunLCV, parameters)
    vals <- c(fit$zscore,fit$pval.gcpzero.2tailed,fit$gcp.pm,fit$gcp.pse,fit$rho.est,fit$rho.err,fit$pval.fullycausal,fit$h2.zscore)
    fields <- c("zscore","p_gcp_zero","gcp","gcp_se","rho","rho_se","p_gcp_plus1","p_gcp_minus1","h2_z1","h2_z2")
    if(length(vals)!=length(fields) || any(!is.finite(vals))) stop("Original fit produced undefined estimates. Check heritability, LD variation, and the selected intercepts")
    if (abs(fit$rho.est)>1) warning("The original unconstrained genetic correlation exceeds the unit range. Inspect its standard error and input compatibility.")
    saveRDS(fit, file.path(out,"original.rds"))
    writeLines(c(paste(fields,collapse="\t"),paste(sprintf("%.17g",vals),collapse="\t")),file.path(out,"result.tsv"))
    writeLines(c("r_version\tsnps\tchromosomes\tblocks",paste(getRversion(),n,length(unique(x$CHR)),blocks,sep="\t")),file.path(out,"runtime.tsv"))
}
notes <- character()
exit <- tryCatch({
    withCallingHandlers(run(), warning=function(w) {
        msg <- conditionMessage(w)
        message("LCV: ",msg)
        notes <<- unique(c(notes,msg))
        invokeRestart("muffleWarning")
    })
    0L
},error=function(e) {
    msg <- conditionMessage(e)
    message("LCV: ",msg)
    if (grepl("singular|system is computationally",msg,ignore.case=TRUE))
        msg <- paste(msg,"Inspect variation in LD and the SNP counts left after intercept trimming in every jackknife block.")
    if (grepl("negative heritability|missing value where TRUE/FALSE",msg,ignore.case=TRUE))
        msg <- paste(msg,"Check signed-effect scaling, ancestry-matched LD, and heritability of each full genome-wide trait.")
    writeLines(paste(msg,"Inspect caller.log."), file.path(out,"diagnosis.txt"))
    2L
})
writeLines(notes,file.path(out,"warnings.txt"))
quit(save="no",status=exit)
