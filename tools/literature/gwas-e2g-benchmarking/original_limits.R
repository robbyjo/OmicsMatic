#!/usr/bin/env Rscript
# Probe unchanged upstream evaluators when their GWAS intersections contain no eligible records.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3) stop("Usage: Rscript original_limits.R UPSTREAM RUNS NEW_OUTPUT")
src <- normalizePath(args[1])
runs <- normalizePath(args[2])
out <- args[3]
if (!dir.create(out,recursive=TRUE)) stop("Output already exists")
out <- normalizePath(out)
chr <- file.path(runs,"chromosome22")
study <- file.path(chr,"results","scE2G_multiome")
sample <- "PBMC_17_B"
ovl <- file.path(chr,"tmp/GWAS_E2G_benchmarking/results/scE2G_multiome/biosamples",sample)
genes <- file.path(src,"resources/UKBiobank.ABCGene.anyabc.tsv")
tss <- file.path(src,"resources/genome_annotation/CollapsedGeneBound.hg38.intGENCODEv43.TSS500bp.bed")
setClass("BenchmarkLimit",slots=c(params="list",input="list",output="list",wildcards="list"))
rows <- data.table::fread(file.path(ovl,"enhancerPredictions.variantIntersection.tsv.gz"),nrows=1)
empty <- file.path(out,"empty.tsv")
unrecognized <- file.path(out,"unrecognized.tsv")
data.table::fwrite(rows[0],empty,sep="\t")
rows$trait <- "UNRECOGNIZED"
data.table::fwrite(rows,unrecognized,sep="\t")
params <- list(biosamples=sample,biosampleGroups="",traitGroups="ALL",TSS=tss,
    genePrioritizationTable=genes,thresholdPval=0.05,numPoPSGenes=2,numPredGenes=2,
    boolean=FALSE,helpful_math=file.path(src,"workflow/scripts/helpful_math.R"))
baseInputs <- list(variantsInt=empty,variantsIntGroups="",
    variantsMerged=file.path(chr,"results/variants/filteredGWASVariants.merged.sorted.tsv.gz"),
    bgVarCount=file.path(chr,"results/variants/bgVariants.distalNoncoding.count.txt"),
    thresholdedPredictionStats=file.path(study,"variant_overlap/bgOverlap.enhancerSetSize.thresholdedPredictions.tsv"),
    thresholdSpan=file.path(study,"thresholdSpan.tsv"),bgVariantsInt=file.path(ovl,"enhancerPredictions.bgVariantIntersection.tsv.gz"))
write.table(data.frame(threshold=2),file.path(out,"above-all.tsv"),row.names=FALSE,quote=FALSE,sep="\t")
tests <- c(link="gene_linking/evaluate_gene_linking.R",
           overlap="variant_overlap/calculate_thresholded_enrichment_recall.R",
           curve="variant_overlap/calculate_enrichment_recall_curve.R",
           curve_above_all="variant_overlap/calculate_enrichment_recall_curve.R")
logrows <- list()
for (mode in names(tests)) {
    cfg <- baseInputs
    if (mode=="link") cfg$variantsInt <- unrecognized
    if (mode=="curve_above_all") {
        cfg$variantsInt <- file.path(ovl,"enhancerPredictions.variantIntersection.tsv.gz")
        cfg$thresholdSpan <- file.path(out,"above-all.tsv")
    }
    dest <- file.path(out,paste0(mode,".tsv"))
    snakemake <- new("BenchmarkLimit",params=params,input=cfg,output=list(res=dest),
                    wildcards=list(method="scE2G_multiome",biosample=sample))
    env <- new.env(parent=.GlobalEnv)
    env$snakemake <- snakemake
    outcome <- tryCatch({sys.source(file.path(src,"workflow/scripts",tests[mode]),envir=env); "PASS"},
                        error=function(e) paste("FAIL",conditionMessage(e)))
    count <- if (file.exists(dest)) nrow(data.table::fread(dest)) else NA_integer_
    logrows[[mode]] <- data.frame(mode=mode,outcome=outcome,file_present=file.exists(dest),rows=count)
}
data.table::fwrite(do.call(rbind,logrows),file.path(out,"original-limits.tsv"),sep="\t",quote=TRUE)
