# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(TRUE)
if (!length(args) || length(args) %% 2L) stop("Incomplete AllelicSeries command")
opt <- as.list(setNames(args[seq(2,length(args),2)],args[seq(1,length(args),2)]))
notes <- character()
note <- function(x) notes <<- unique(c(notes,gsub("[\r\n]+[[:space:]]*"," ",x)))
fail <- function(x,code) {
    if (length(notes)) writeLines(notes,"upstream-warnings.txt")
    writeLines(x,"source-error.txt")
    message(x)
    quit(save="no",status=code)
}
if (!requireNamespace("AllelicSeries",quietly=TRUE))
    fail("Install the compiled AllelicSeries package and its dependencies, then select --r-library",3L)
version <- as.character(utils::packageVersion("AllelicSeries"))
if (!(version %in% c("0.1.1.2","0.1.1.5")) || (!is.null(opt$release) && opt$release != version))
    fail(paste("Found AllelicSeries",version,"in",find.package("AllelicSeries"),". Select the requested 0.1.1.2 or 0.1.1.5 release"),3L)

read_keyed <- function(path,columns=character()) {
    d <- utils::read.delim(path,colClasses="character",check.names=FALSE,quote="",comment.char="",
                           na.strings=character(),fill=FALSE,row.names=NULL)
    if (!nrow(d) || any(!nzchar(names(d))) || anyDuplicated(names(d)) || !all(c("id",columns) %in% names(d)))
        stop("Require named, nonduplicate TSV columns id ",paste(columns,collapse=" ")," and data rows in ",path)
    if (any(!nzchar(d$id)) || anyDuplicated(d$id)) stop("Empty or duplicate id in ",path)
    d
}
nums <- function(x,field) {
    n <- suppressWarnings(as.numeric(x))
    if (!length(n) || any(!is.finite(n))) stop("Expected finite numbers in ",field)
    n
}
integers <- function(x,field) {
    y <- nums(x,field)
    if (any(y != trunc(y)) || any(abs(y) > .Machine$integer.max)) stop("Require integer ",field)
    as.integer(y)
}
align <- function(actual,expected,axis) {
    if (length(actual) != length(expected) || anyDuplicated(actual) || !setequal(actual,expected))
        stop(axis," identifiers disagree. Supply exactly the same distinct IDs on both axes")
    match(expected,actual)
}
matrix_data <- function(d,label) {
    m <- as.matrix(d[,setdiff(names(d),"id"),drop=FALSE])
    if (!ncol(m)) stop(label," contains no data columns")
    out <- matrix(nums(m,label),nrow=nrow(m),ncol=ncol(m),dimnames=list(d$id,colnames(m)))
    out
}
as_flag <- function(key) identical(opt[[key]],"true")
csv_values <- function(key) {
    values <- nums(strsplit(opt[[key]],",",fixed=TRUE)[[1]],key)
    if (endsWith(opt[[key]],",")) stop("Empty final value in --",key)
    values
}
write_tsv <- function(d,file) {
    d <- as.data.frame(d,check.names=FALSE)
    for (k in names(d)) if (is.numeric(d[[k]])) d[[k]] <- sprintf("%.17g",d[[k]])
    utils::write.table(d,file,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
summary_inputs <- function() {
    d <- read_keyed(opt$input,c("anno","beta","se"))
    p <- list(anno=integers(d$anno,"anno"),beta=nums(d$beta,"beta"),se=nums(d$se,"se"))
    if (any(p$se <= 0)) stop("Summary standard errors must be positive")
    if ("maf" %in% names(d)) {
        p$maf <- nums(d$maf,"maf")
        if (any(p$maf < 0 | p$maf > 1)) stop("Allele frequencies must lie in [0,1]")
        if (any(p$maf > 0.5)) note("Some supplied allele frequencies exceed 0.5. Check the direction of the effect allele, sign of beta and LD orientation. Original frequencies were passed unchanged.")
    }
    if (!is.null(opt$ld)) {
        ld <- matrix_data(read_keyed(opt$ld),"LD")
        p$ld <- ld[align(rownames(ld),d$id,"LD rows"),align(colnames(ld),d$id,"LD columns"),drop=FALSE]
        if (max(abs(p$ld-t(p$ld)))>1e-8 || max(abs(diag(p$ld)-1))>1e-8 || any(abs(p$ld)>1+1e-8))
            stop("Require a symmetric LD correlation matrix with unit diagonal")
    }
    if (!is.null(opt$eps)) {
        p$eps <- nums(opt$eps,"eps")
        if (length(p$eps)!=1L || p$eps<=0) stop("--eps must be positive")
    }
    if (!is.null(opt$lambda)) {
        p$lambda <- csv_values("lambda")
        if (length(p$lambda)!=3L) stop("--lambda requires three values")
    }
    p
}
genotype_inputs <- function() {
    ann <- read_keyed(opt$annotations,"anno")
    geno <- matrix_data(read_keyed(opt$genotypes),"genotypes")
    geno <- geno[,align(colnames(geno),ann$id,"Genotype variants vs annotations"),drop=FALSE]
    if (any(geno<0 | geno>2)) stop("Genotypes must be counted-allele dosages in [0,2]")
    pheno <- read_keyed(opt$phenotypes,"pheno")
    p <- list(anno=integers(ann$anno,"anno"),geno=geno,
              pheno=nums(pheno$pheno[align(pheno$id,rownames(geno),"Phenotype samples")],"pheno"))
    if (!is.null(opt$covariates)) {
        cmat <- matrix_data(read_keyed(opt$covariates),"covariates")
        p$covar <- cmat[align(rownames(cmat),rownames(geno),"Covariate samples"),,drop=FALSE]
    }
    if (!is.null(opt[["add-intercept"]])) {
        if (version=="0.1.1.2") fail("AllelicSeries 0.1.1.2 has no add_intercept option. Supply your intended intercept in --covariates and omit --add-intercept, or select release 0.1.1.5",3L)
        p$add_intercept <- as_flag("add-intercept")
    }
    if (as_flag("binary") && !setequal(p$pheno,c(0,1))) stop("A binary phenotype must contain both 0 and 1")
    p
}
run <- function() {
    writeLines(c(paste("AllelicSeries",version),R.version.string,paste("SKAT",utils::packageVersion("SKAT")),
                 paste("RNOmni",utils::packageVersion("RNOmni")),paste("CompQuadForm",utils::packageVersion("CompQuadForm"))),"runtime-versions.txt")
    if (!is.null(opt$seed)) set.seed(as.integer(opt$seed))
    op <- opt$operation
    p <- if (op=="original-summary") summary_inputs() else genotype_inputs()
    dir.create("original",showWarnings=FALSE)
    if (op=="original-sumstats") {
        p$is_binary <- as_flag("binary")
        fit <- do.call(AllelicSeries::CalcSumstats,p)
        saveRDS(fit,"original/sumstats.rds")
        ids <- colnames(p$geno)
        d <- fit$sumstats
        if (!is.data.frame(d) || nrow(d)!=length(ids) || !all(c("anno","beta","se","maf","p") %in% names(d)) ||
            !is.matrix(fit$ld) || !identical(dim(fit$ld),c(length(ids),length(ids)))) stop("Original summary/LD dimensions disagree with input variants")
        if (any(!is.finite(as.matrix(d))) || any(!is.finite(fit$ld)) || any(d$se<=0))
            stop("Original CalcSumstats returned nonfinite statistics, nonpositive SE or undefined LD. Check monomorphic variants, model rank and covariates")
        write_tsv(data.frame(id=ids,d[,c("anno","beta","se","maf","p")],check.names=FALSE),"sumstats.tsv")
        colnames(fit$ld) <- ids
        write_tsv(data.frame(id=ids,fit$ld,check.names=FALSE),"ld.tsv")
        return(invisible(NULL))
    }
    if (!is.null(opt$weights)) {
        p$weights <- csv_values("weights")
        if (any(p$weights<0) || !any(p$weights>0)) stop("At least one category weight must be positive and all weights nonnegative")
    }
    if (!is.null(opt[["pval-weights"]])) {
        p$pval_weights <- csv_values("pval-weights")
        if (any(p$pval_weights<0) || !any(p$pval_weights>0) || (op=="original-summary" && length(p$pval_weights)!=3L))
            stop("Require nonnegative omnibus weights with positive total, three values for COASTSS")
    }
    if (op=="original-genotype") {
        p$is_pheno_binary <- as_flag("binary")
        for (key in c("apply-int","score-test","min-mac","ptv-anno"))
            if (!is.null(opt[[key]])) p[[gsub("-","_",key)]] <- if (key %in% c("apply-int","score-test")) as_flag(key) else integers(opt[[key]],key)
        if (!is.null(p$min_mac) && p$min_mac<0) stop("--min-mac must be nonnegative")
        if (!is.null(p$ptv_anno) && p$ptv_anno<1) stop("--ptv-anno must be positive")
        p$include_orig_skato_all <- as_flag("include-skato-all")
        p$include_orig_skato_ptv <- as_flag("include-skato-ptv")
        p$return_omni_only <- as_flag("omni-only")
        fit <- do.call(AllelicSeries::COAST,p)
    } else {
        fit <- do.call(AllelicSeries::COASTSS,p)
    }
    saveRDS(fit,"original/fit.rds")
    if (!methods::is(fit,"COAST")) {
        if (op=="original-genotype" && as_flag("omni-only") && length(fit)==1L && is.numeric(fit) && is.finite(fit)) {
            write_tsv(data.frame(test="omni",type="omni",pval=as.numeric(fit)),"pvalues.tsv")
            return(invisible(NULL))
        }
        stop("Original AllelicSeries returned no reportable COAST result. Inspect variant counts, observed alleles, category assignments and --min-mac")
    }
    write_tsv(fit@Pvals,"pvalues.tsv")
    write_tsv(fit@Betas,"betas.tsv")
    if (!is.null(fit@Counts)) write_tsv(fit@Counts,"counts.tsv")
}
tryCatch(withCallingHandlers(run(),warning=function(w) note(paste("Original AllelicSeries warning.",conditionMessage(w)))),
         error=function(e) fail(conditionMessage(e),2L))
if (length(notes)) writeLines(notes,"upstream-warnings.txt")
