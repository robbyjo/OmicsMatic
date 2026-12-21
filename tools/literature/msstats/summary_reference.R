# Compare with original Bioconductor MSstats. No patient or cohort records.
suppressPackageStartupMessages(library(MSstats))
stopifnot(as.character(packageVersion("MSstats"))=="4.8.7",
          as.character(packageVersion("MSstatsConvert"))=="1.10.5")
data.table::setDTthreads(1L)
stopifnot(!length(list.files(pattern="\\.tsv$")))
data("DDARawData",package="MSstats")
save.table <- function(x,file) {
    x <- as.data.frame(x)
    n <- vapply(x,is.numeric,logical(1))
    x[n] <- lapply(x[n],function(val) ifelse(is.na(val),NA_character_,sprintf("%.17g",val)))
    write.table(x,paste0(file,".tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
save.table(DDARawData,"features")
groups <- paste0("C",1:6)
pairs <- combn(groups,2)
contrast <- t(vapply(seq_len(ncol(pairs)),function(i)
    as.numeric(groups==pairs[2,i])-as.numeric(groups==pairs[1,i]),numeric(6)))
dimnames(contrast) <- list(paste(pairs[2,],pairs[1,],sep="-"),groups)
for (method in c("none","equalizeMedians","quantile")) {
    set.seed(1)
    proc <- dataProcess(DDARawData,normalization=if (method=="none")FALSE else method,
                        use_log_file=FALSE,verbose=FALSE)
    save.table(proc$ProteinLevelData,paste0(method,"-runs"))
    save.table(proc$FeatureLevelData,paste0(method,"-features"))
    stopifnot(identical(levels(proc$ProteinLevelData$GROUP),groups))
    tab <- groupComparison(contrast,proc,save_fitted_models=TRUE,
                           use_log_file=FALSE,verbose=FALSE)$ComparisonResult
    stopifnot(nrow(tab)==90L)
    err <- qt(.975,tab$DF)*tab$SE
    tab$ci95_lower <- tab$log2FC-err
    tab$ci95_upper <- tab$log2FC+err
    save.table(tab,paste0(method,"-contrasts"))
}
