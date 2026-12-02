# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Unmodified original minfi 1.40 operations; the Python controller owns all paths.
args<-commandArgs(TRUE)
stopifnot(length(args)==2L,as.character(getRversion())=="4.1.3")
root<-args[[1]];profile<-args[[2]]
stopifnot(profile %in% c("raw","noob","illumina","quantile","funnorm","noob-quantile"))
.libPaths(c("/runtime/library",.libPaths()))
stopifnot(requireNamespace("minfi",quietly=TRUE),as.character(packageVersion("minfi"))=="1.40.0",
 normalizePath(find.package("minfi"))=="/runtime/library/minfi")
suppressPackageStartupMessages(library(minfi))
BiocParallel::register(BiocParallel::SerialParam())
set.seed(20261201L)
options(warn=1)
writeLines(capture.output(sessionInfo()),file.path(root,"SESSION.txt"))
samples<-read.delim(file.path(root,"samples.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(identical(names(samples),c("sample_id","basename")),nrow(samples)>0L,
 !anyNA(samples),!anyDuplicated(samples$sample_id),!anyDuplicated(samples$basename))
writeMatrix<-function(x,name) {
 stopifnot(is.matrix(x),is.numeric(x),!is.null(rownames(x)),!is.null(colnames(x)),
   !anyNA(rownames(x)),!anyNA(colnames(x)),!anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)),
   !any(grepl("[\r\n\t]",c(rownames(x),colnames(x)))))
 path<-file.path(root,"assays",name);dir.create(path)
 writeLines(rownames(x),file.path(path,"rows.txt"),useBytes=TRUE)
 writeLines(colnames(x),file.path(path,"columns.txt"),useBytes=TRUE)
 con<-file(file.path(path,"values.f64le"),"wb");on.exit(close(con))
 writeBin(as.double(x),con,size=8L,endian="little")
 jsonlite::write_json(list(rows=nrow(x),columns=ncol(x),order="column-major",type="IEEE754-binary64-little-endian",
  NA_real_bits="7ff00000000007a2",NA_count=sum(is.na(x)&!is.nan(x)),NaN_count=sum(is.nan(x)),
  positive_infinity_count=sum(x==Inf,na.rm=TRUE),negative_infinity_count=sum(x== -Inf,na.rm=TRUE)),
  file.path(path,"MATRIX.json"),pretty=TRUE,auto_unbox=TRUE)
}
withCallingHandlers({
 rg<-minfi::read.metharray(file.path(root,"inputs",samples$basename),extended=TRUE,verbose=TRUE,force=FALSE)
 stopifnot(ncol(rg)==nrow(samples))
 sampleNames(rg)<-samples$sample_id
 # Explicit supported original manifest editions; reject unknown arrays instead of forcing a type.
 ann<-annotation(rg)
 stopifnot(ann[["array"]] %in% c("IlluminaHumanMethylation450k","IlluminaHumanMethylationEPIC"))
 raw<-minfi::preprocessRaw(rg)
 object<-switch(profile,raw=raw,noob=minfi::preprocessNoob(rg),
   illumina=minfi::preprocessIllumina(rg),quantile=minfi::preprocessQuantile(rg),
   funnorm=minfi::preprocessFunnorm(rg),
   `noob-quantile`=minfi::preprocessQuantile(minfi::preprocessNoob(rg)))
 dir.create(file.path(root,"assays"))
 writeMatrix(minfi::getRed(rg),"raw-red");writeMatrix(minfi::getGreen(rg),"raw-green")
 writeMatrix(minfi::getMeth(raw),"raw-meth");writeMatrix(minfi::getUnmeth(raw),"raw-unmeth")
 writeMatrix(minfi::detectionP(rg),"detection-p")
 writeMatrix(minfi::getBeta(object),"beta");writeMatrix(minfi::getM(object),"m-value")
 writeMatrix(minfi::getCN(object),"copy-number")
 isMethyl<-is(object,"MethylSet")||is(object,"GenomicMethylSet")
 if(isMethyl) {writeMatrix(minfi::getMeth(object),"meth");writeMatrix(minfi::getUnmeth(object),"unmeth")}
 saveRDS(object,file.path(root,"original-object.rds"),compress=FALSE,version=3)
 jsonlite::write_json(list(status="COMPLETE_ORIGINAL_MINFI140_PREPROCESSING",profile=profile,
   R=as.character(getRversion()),minfi=as.character(packageVersion("minfi")),class=class(object),
   array=as.list(ann),input_samples=ncol(rg),input_addresses=nrow(rg),raw_probes=nrow(raw),output_probes=nrow(object),
   output_samples=ncol(object),output_sample_order=sampleNames(object),methyl_set=isMethyl,stored_assays=assayNames(object),
   random_seed=20261201L,original_defaults=TRUE,source_or_namespace_modified=FALSE,
   author_cohort_or_paper_reproduced=FALSE,independent_normalization_refit=FALSE,whole_goal_complete=FALSE),
   file.path(root,"ORIGINAL-COMPLETED.json"),pretty=TRUE,auto_unbox=TRUE)
},warning=function(w)cat(conditionMessage(w),"\n",file=file.path(root,"ORIGINAL-WARNINGS.txt"),append=TRUE))
