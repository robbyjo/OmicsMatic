# Run the release-specific unpaired test function and the selected paper preprocessing.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)==9L)
input <- a[1]; src <- a[2]; prep <- a[3]; case <- a[4]; control <- a[5]
pooled <- a[6]=="pooled"; direction <- a[7]; zero <- a[8]; dest <- a[9]
options(digits=17,warn=1)
packages <- switch(prep,prepared=character(),quantile="aroma.light",
                   "knn-log2-quantile"=c("impute","aroma.light"))
for(pkg in packages) if (!requireNamespace(pkg,quietly=TRUE)) {
    message("Missing R package ",pkg,". Install it in the library used by this Rscript.")
    quit(status=3L)
}
writeTable <- function(x,name) write.table(x,file.path(dest,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
tab <- read.delim(input,header=FALSE,colClasses="character",check.names=FALSE,
                  na.strings=character(),quote="",comment.char="",fill=FALSE,blank.lines.skip=FALSE)
stopifnot(nrow(tab)>=3L,tab[1,1]=="feature",tab[2,1]=="group")
ids <- unname(unlist(tab[1,-1])); groups <- unname(unlist(tab[2,-1]))
stopifnot(!anyDuplicated(ids),all(nzchar(trimws(ids))),all(groups %in% c(case,control)),
          sum(groups==case)>=2L,sum(groups==control)>=2L)
features <- tab[-c(1,2),1]
stopifnot(all(nzchar(trimws(features))),!anyDuplicated(features))
txt <- as.matrix(tab[-c(1,2),-1,drop=FALSE])
missing <- txt %in% c("","NA")
x <- matrix(suppressWarnings(as.numeric(txt)),nrow=nrow(txt),dimnames=list(features,ids))
stopifnot(all(is.finite(x[!missing])))
x[missing] <- NA_real_
warnings <- character()
if(prep=="knn-log2-quantile") {
    if(any(x<0,na.rm=TRUE)) stop("Expected nonnegative raw intensities.")
    if(zero=="missing") x[x==0] <- NA_real_
    keep <- rowMeans(is.na(x))<=0.5
    writeTable(data.frame(feature=features,missing_count=rowSums(is.na(x)),retained=keep),"missingness.tsv")
    if(!any(keep)) stop("No features pass the 50 percent missingness filter.")
    x <- x[keep,,drop=FALSE]
    if(anyNA(x)) {
        v <- if(direction=="features") x else t(x)
        # Match the selected MetaboAnalyst impute.knn orientation and its package defaults.
        if(nrow(v)<10L) stop("Default impute.knn uses k=10. Choose a supported neighbor orientation or supply a prepared matrix.")
        nmissing <- sum(is.na(x))
        filled <- impute::impute.knn(v)$data
        x <- if(direction=="features") filled else t(filled)
        warnings <- c(warnings,paste(nmissing,"cells were imputed. Review missingness.tsv and the selected neighbor orientation."))
    }
    if(anyNA(x) || any(x<=0)) stop("Nonpositive or missing values remain before log2 transformation. Check the zero policy.")
    ratio <- rowMeans(x[,groups==case,drop=FALSE])/rowMeans(x[,groups==control,drop=FALSE])
    writeTable(data.frame(feature=rownames(x),prelog_mean_ratio=signif(ratio,5),log2_ratio=signif(log2(ratio),5)),"prelog_effects.tsv")
    x <- log2(x)
}
if(anyNA(x)) stop("Missing values in the test matrix. Supply prepared intensities or select raw KNN preprocessing.")
if(prep!="prepared") {
    dn <- dimnames(x)
    x <- aroma.light::normalizeQuantile(x)
    dimnames(x) <- dn
}
stopifnot(all(is.finite(x)))
writeTable(data.frame(feature=rownames(x),x,check.names=FALSE),"tested_matrix.tsv")
up <- new.env(parent=globalenv())
sys.source(src,envir=up)
caseCols <- which(groups==case); controlCols <- which(groups==control)
# Original drivers expect samples down rows and features across columns.
stat <- up$.get.ttest.res(t(x),caseCols,controlCols,paired=FALSE,equal.var=pooled,nonpar=FALSE)
stopifnot(is.matrix(stat),nrow(stat)==nrow(x),ncol(stat)==2L)
p <- unname(stat[,2])
# Record rows on which the two-sided Student/Welch fit fails. Release-era
# upstream functions differ in whether they try a rank-sum test in that case.
failedT <- apply(x,1,function(row) inherits(try(stats::t.test(row[caseCols],row[controlCols],var.equal=pooled),silent=TRUE),"try-error"))
if(any(failedT) || any(!is.finite(p)))
    warnings <- c(warnings,"Some protein t-tests failed or had undefined p-values. Check the original_t_failed and statistic columns and R.log for release-specific fallback tests.")
writeTable(data.frame(feature=rownames(x),mean_difference=rowMeans(x[,caseCols,drop=FALSE])-rowMeans(x[,controlCols,drop=FALSE]),
                      statistic=unname(stat[,1]),p=p,p_lt_0.05=p<0.05,original_t_failed=failedT),
           "tests.tsv")
if(prep=="quantile") {
    medCase <- apply(x[,caseCols,drop=FALSE],1,median)
    medControl <- apply(x[,controlCols,drop=FALSE],1,median)
    fc <- ifelse(medCase>medControl,2^(medCase-medControl),-2^(medControl-medCase))
    writeTable(data.frame(feature=rownames(x),case_median=medCase,control_median=medControl,
                          signed_median_fold_case_over_control=fc),"median_effects.tsv")
}
writeTable(data.frame(package=c("R",packages),version=c(as.character(getRversion()),
                  vapply(packages,function(n) as.character(packageVersion(n)),character(1)))),"versions.tsv")
if(length(warnings)) writeLines(warnings,file.path(dest,"warnings.txt"))
