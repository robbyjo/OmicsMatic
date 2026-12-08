# Restore the authors' original ATC2 arrays and attach their GRCh38 genetic map.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1])
suppressPackageStartupMessages({library(numbat); library(dplyr); library(GenomicRanges)})
stopifnot(as.character(packageVersion("numbat")) == "1.4.2")
target <- file.path(root, "data")
load(file.path(target, "count_mat_ATC2.rda"))
load(file.path(target, "df_allele_ATC2.rda"))
load(file.path(target, "genetic_map_hg38.rda"))
markers <- df_allele_ATC2 %>% distinct(snp_id, CHROM, POS)
gmap <- genetic_map_hg38
hits <- as.data.frame(findOverlaps(
    GRanges(markers$CHROM, IRanges(markers$POS, markers$POS)),
    GRanges(gmap$CHROM, IRanges(gmap$start, gmap$end))))
# The original preprocess_allele uses inclusive overlaps and prefers the later
# start at a shared endpoint. The original phased calls are already present.
hit_map <- hits %>% transmute(marker=queryHits, start=gmap$start[subjectHits], cM=gmap$cM[subjectHits]) %>%
    arrange(marker, desc(start)) %>% distinct(marker,.keep_all=TRUE)
markers$cM <- hit_map$cM[match(seq_len(nrow(markers)), hit_map$marker)]
alleles <- df_allele_ATC2 %>% left_join(markers %>% select(snp_id,cM),by="snp_id") %>%
    filter(GT %in% c("1|0","0|1")) %>% select(cell,snp_id,CHROM,POS,cM,REF,ALT,AD,DP,GT,gene)
baseline <- numbat::df_allele_example
shared <- inner_join(
    alleles %>% filter(CHROM==5) %>% select(cell,snp_id,cM,AD,DP,GT),
    baseline %>% select(cell,snp_id,cM,AD,DP,GT),by=c("cell","snp_id"),suffix=c("_now","_then"))
stopifnot(nrow(shared)>1000, all(shared$GT_now==shared$GT_then),
          all(shared$DP_now==shared$DP_then), all(shared$AD_now==shared$AD_then))
out <- file.path(root,"inputs")
dir.create(out,showWarnings=FALSE)
saveRDS(count_mat_ATC2,file.path(out,"counts.rds"))
saveRDS(as.matrix(numbat::ref_hca),file.path(out,"reference.rds"))
saveRDS(alleles,file.path(out,"alleles.rds"))
saveRDS(numbat::count_mat_example,file.path(out,"chr5-counts.rds"))
saveRDS(numbat::df_allele_example,file.path(out,"chr5-alleles.rds"))
write.table(data.frame(genes=nrow(count_mat_ATC2),cells=ncol(count_mat_ATC2),old_allele_rows=nrow(df_allele_ATC2),
    allele_rows=nrow(alleles),distinct_snps=length(unique(alleles$snp_id)),cm_missing=sum(is.na(alleles$cM)),
    matched_chr5_rows=nrow(shared),chr5_identical_cm=sum(shared$cM_now==shared$cM_then,na.rm=TRUE)),
    file=file.path(root,"input-counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
