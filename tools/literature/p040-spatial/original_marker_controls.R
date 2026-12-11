# Run targeted error checks on a small subset of the deposited P040 cells.
# Arguments: marker_summaries.R, study SPE or study ROI RDS, new output directory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, !file.exists(args[3]))
dir.create(args[3],recursive=TRUE)
out <- normalizePath(args[3])
adapter <- normalizePath(args[1])
suppressPackageStartupMessages(library(SpatialExperiment))
source <- readRDS(args[2])
subset <- source[c("CD11c","CD8a","CD141"),seq_len(min(180L,ncol(source)))]
stopifnot(ncol(subset)>=20L)
assay(subset,"exprs")[2,] <- 0
assay(subset,"exprs")[3,1] <- NA_real_
fixture <- file.path(out,"fault-controls.rds")
saveRDS(subset,fixture)
internal <- function(mode,input,target,wanted,env=character()) {
    path <- file.path(out,target)
    logfile <- file.path(out,paste0(target,"-",wanted,".log"))
    rc <- system2(file.path(R.home("bin"),"Rscript"),args=c("--vanilla",shQuote(adapter),mode,
                     "--spe",shQuote(input),"--out",shQuote(path)),stdout=logfile,stderr=logfile,env=env)
    stopifnot(rc==wanted)
    status <- if (file.exists(file.path(path,"status.tsv"))) read.delim(file.path(path,"status.tsv"))$status else NA
    data.frame(case=target,exit_code=rc,status=status)
}
partial <- internal("snr",fixture,"partial",2L)
fits <- read.delim(file.path(out,"partial","marker-snr.tsv"))
stopifnot(identical(fits$status,c("completed","failed","failed")),
          grepl("Constant expression",fits$diagnostic[2]),grepl("nonfinite",fits$diagnostic[3]))
zero <- file.path(out,"no-type.rds")
rowData(subset)$marker_class <- rep("state",nrow(subset))
saveRDS(subset,zero)
r <- list(partial,internal("group-means",zero,"no-types",2L),
          internal("snr",file.path(out,"absent.rds"),"no-file",3L))
# In the recorded environment mclust lives in an isolated, extra library.
# Verify this precondition so this test never masks an actually installed package.
base_check <- system2(file.path(R.home("bin"),"Rscript"),args=c("--vanilla","-e",
    shQuote("quit(status=if (requireNamespace('mclust',quietly=TRUE)) 1 else 0)")),
    env=c("R_LIBS_USER=/nonexistent-p040-control-library"))
if (base_check==0L) {
    r <- c(r,list(internal("snr",fixture,"no-package",3L,env="R_LIBS_USER=/nonexistent-p040-control-library")))
}
before <- tools::md5sum(file.path(out,"partial","status.tsv"))
used <- internal("snr",fixture,"partial",2L)
stopifnot(before==tools::md5sum(file.path(out,"partial","status.tsv")))
used$case <- "existing-output";used$status <- "previous result preserved"
r <- c(r,list(used))
write.table(do.call(rbind,r),file.path(out,"cases.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
