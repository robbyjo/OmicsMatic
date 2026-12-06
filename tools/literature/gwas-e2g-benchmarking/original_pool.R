#!/usr/bin/env Rscript
# Call the original plotting helper functions on all full upstream result rows.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("Usage: Rscript original_pool.R UPSTREAM RUNS NEW_OUTPUT")
src <- normalizePath(args[1])
runs <- normalizePath(args[2])
out <- args[3]
if (!dir.create(out,recursive=TRUE)) stop("Output already exists")
source(file.path(src,"workflow/scripts/helpful_math.R"))
inputs <- c(curve="chromosome22/results/scE2G_multiome/variant_overlap/enrichmentRecallAcrossThresholds.forBiosamplePBMC_17_B.tsv.gz",
            overlap="chromosome22/results/scE2G_multiome/variant_overlap/enrichmentRecall.thresholded.traitByBiosample.tsv.gz",
            link="genome-linking/results/scE2G_multiome/gene_linking/precisionRecall.traitByBiosample.tsv.gz",
            baseline="genome-linking/results/baseline/gene_linking/precisionRecall.byTrait.tsv.gz")
for (mode in names(inputs)) {
    srcdata <- data.table::fread(file.path(runs,inputs[mode])) %>%
        mutate(pred_name_long=method, hex="#792374")
    result <- switch(mode,
       curve=summarize_grouped_enrichment_recall(group_by(srcdata,threshold,method),0.05),
       overlap=summarize_grouped_enrichment_recall(group_by(srcdata, method,pred_name_long,hex),0.05),
       link=summarize_grouped_precision_recall(group_by(srcdata, method,pred_name_long,intersectPoPS),0.05,"enhancers"),
       baseline=summarize_grouped_precision_recall(group_by(srcdata, method,pred_name_long),0.05,"baseline"))
    result <- as.data.frame(result)
    if (mode=="overlap") result$hex <- NULL
    result$pred_name_long <- NULL
    data.table::fwrite(result,file.path(out,paste0(mode,".tsv")),sep="\t",quote=FALSE)
}
