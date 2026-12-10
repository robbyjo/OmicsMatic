# Public supplementary tables for the human P239 protein analysis.
# Use Rscript p239_tables.R INPUT_DIRECTORY OUTPUT_DIRECTORY.
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
inputs <- args[1]
out <- args[2]
read_table <- function(file, sheet, skip) {
  x <- as.data.frame(read_excel(file.path(inputs, file), sheet = sheet, skip = skip))
  names(x) <- trimws(gsub("[[:space:]]+", " ", names(x)))
  x
}
write_table <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}

reported <- read_table("Data-S1.xlsx", "ST2b", 1)
stopifnot(identical(names(reported), c("Protein","N SNPs","OR","P","95% CI","Drug","Relationship")))
write_table(reported, "reported.tsv")

# Ensembl GRCh38 gene spans, versioned stable IDs from the symbol lookup service.
genes <- data.frame(gene = c("APOC3","ALDH2","FLT1"),
                    ensembl = c("ENSG00000110245.14","ENSG00000111275.15","ENSG00000102755.15"),
                    chrom = c("chr11","chr12","chr13"),
                    start = c(116827019,111766887,28299540),
                    end = c(116835254,111817532,28495288))
pqtl <- read_table("deCODE-pQTL.xlsx", "ST02", 2)
stopifnot(nrow(pqtl) == 28191L)
same_chr <- merge(pqtl, genes, by.x = "gene (prot.)", by.y = "gene")
same_chr <- same_chr[same_chr[["chr (var.)"]] == same_chr$chrom, ]
candidates <- with(same_chr, data.frame(
    gene = same_chr[["gene (prot.)"]], ensembl, gene_start = start, gene_end = end,
    assay = SeqId, chrom = sub("^chr", "", chrom), pos = same_chr[["pos (var.)"]],
    rsid = variant, allele = Amin, other = Amaj, frequency = same_chr[["MAF (%)"]]/100,
    beta = same_chr[["beta (unadj.)"]], mlogp = same_chr[["-Log10(P) (unadj.)"]],
    conditional_beta = same_chr[["beta (adj.)"]]))
candidates$distance_to_gene <- with(candidates, pmax(gene_start-pos, pos-gene_end, 0))
candidates$passes <- with(candidates, distance_to_gene <= 250000 & mlogp > -log10(5e-8))
write_table(candidates, "candidates.tsv")

# Query the source GWAS discovery and credible-set supplements by pQTL rsID.
lead <- read_table("MVP-reported.xlsx", "2", 2)
credible <- read_table("MVP-reported.xlsx", "12", 2)
lookups <- unique(candidates$rsid[candidates$passes])
mvp <- data.frame(rsid = lookups,
                  trans_ancestry_lead = lookups %in% lead[["Marker Name"]],
                  trans_ancestry_credible_set = lookups %in% credible[["CS.SNP"]])
write_table(mvp, "mvp-lookup.tsv")
