# Independent DEXSeq calls on six GEUVADIS TSI LCLs stratified by rs2248374 genotype.
# Run from its reference directory with the input directory and profile as arguments.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(trailingOnly=TRUE)
input <- normalizePath(args[[1]])
study <- args[[2]]=="p201"
read_input <- function(name) read.delim(file.path(input,name),check.names=FALSE)
counts <- read_input(if (study) "counts.tsv" else "rounded.tsv")
meta <- read_input("samples.tsv")
rownames(meta) <- meta$sample_id
meta$condition <- factor(meta$condition,levels=c("AA","G_carrier"))
select <- meta$sample_id
data <- round(as.matrix(counts[,select]))
group <- counts$gene_id
feature <- counts$feature_id
reduced <- if (study) ~sample+exon+exon:log_library_size else ~sample+exon
full <- if (study) ~sample+exon+exon:log_library_size+condition:exon else ~sample+exon+condition:exon
md <- meta[,if (study) c("condition","log_library_size") else "condition",drop=FALSE]
dds <- DEXSeqDataSet(data,md,full,feature,group)
dds <- estimateSizeFactors(dds)
dds <- estimateDispersions(dds,quiet=TRUE)
dds <- testForDEU(dds,reducedModel=reduced)
if (!study) dds <- estimateExonFoldChanges(dds,fitExpToVar="condition",denominator="AA")
dxr <- DEXSeqResults(dds,independentFiltering=!study)
geneq <- perGeneQValue(dxr)
saveRDS(dds,"fit.rds")
saveRDS(dxr,"results.rds")
saveRDS(geneq,"geneq.rds")
if (study) {
    a <- as.matrix(read_input("abundance.tsv")[,select])
    design <- model.matrix(~0+condition+log_library_size,data=meta)
    corrected <- limma::removeBatchEffect(log2(a+1),design=design[,1:2],
            covariates=design[,3,drop=FALSE],method="robust")
    corrected <- 2^corrected-1
    corrected[corrected<0] <- 0
    fractions <- corrected
    for (gene in unique(group)) {
        index <- which(group==gene)
        fractions[index,] <- round(round(sweep(corrected[index,,drop=FALSE],2,colSums(corrected[index,,drop=FALSE]),"/"),4),3)
    }
    f1 <- rowMeans(fractions[,meta$condition=="AA"],na.rm=TRUE)
    f2 <- rowMeans(fractions[,meta$condition=="G_carrier"],na.rm=TRUE)
    gq <- sapply(split(dxr$padj,group),function(x) min(c(1,x),na.rm=TRUE))
    saveRDS(list(fractions=fractions,IF1=f1,IF2=f2,dIF=f2-f1,IF_overall=rowMeans(fractions,na.rm=TRUE),
            isoform_switch_q_value=dxr$padj,gene_switch_q_value=gq[group],
            significant_switch=dxr$padj<.05 & abs(f2-f1)>.1),"usage.rds")
}
