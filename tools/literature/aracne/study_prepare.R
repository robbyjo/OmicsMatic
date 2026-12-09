# Prepare a declared, untreated-in-the-assay subset of the published CUMC resection series.
# Rscript study_prepare.R <directory of original references> <new output directory>
args <- commandArgs(TRUE)
stopifnot(length(args) == 2, !dir.exists(args[2]), dir.create(args[2]))
sources <- normalizePath(args[1])
out <- normalizePath(args[2])
suppressPackageStartupMessages({library(DESeq2); library(data.table); library(readxl); library(jsonlite)})
input <- function(n) file.path(sources, n)
write_json <- function(x, n) writeLines(toJSON(x, pretty=TRUE, auto_unbox=TRUE, digits=16), file.path(out,n))
geo_file <- gzfile(input("GSE143584_family.soft.gz"), "rt")
lines <- readLines(geo_file)
close(geo_file)
starts <- which(startsWith(lines, "^SAMPLE = "))
ends <- c(starts[-1] - 1L, length(lines))
samples <- rbindlist(lapply(seq_along(starts), function(i) {
    block <- sub("^!Sample_characteristics_ch1 = patient id: ",
                 "!Sample_characteristics_ch1 = patient_id: ", lines[starts[i]:ends[i]])
    field <- function(prefix) {
        v <- block[startsWith(block, prefix)]
        stopifnot(length(v) == 1)
        substring(v, nchar(prefix)+1)
    }
    data.table(gsm=field("^SAMPLE = "), title=field("!Sample_title = "),
               patient=field("!Sample_characteristics_ch1 = patient_id: "),
               compartment=field("!Sample_characteristics_ch1 = compartment: "),
               group=field("!Sample_characteristics_ch1 = group: "),
               organism=field("!Sample_organism_ch1 = "))
}))
batch <- read_excel(input("GSE143584_batch_edit.xlsx"), col_types="text")
batch_samples <- samples[match(batch$Sample, gsm)]
stopifnot(nrow(samples) == 401, all(samples$organism=="Homo sapiens"), !anyDuplicated(samples$title),
          nrow(batch)==366, identical(batch_samples$title,batch$Title),
          identical(batch_samples$patient,batch$patient_id),
          all(samples[!gsm %in% batch$Sample]$compartment=="Stroma"))
epi <- samples[compartment == "Epithelium"]
stopifnot(nrow(epi)==242, all(c("Primary", "PanIN", "IPMN") %in% epi$group))
counts <- fread(cmd=paste("gzip -dc",shQuote(input("GSE143584_CUMC_PDAC_Interactome_Counts.tab.gz"))),
                check.names=FALSE, na.strings=NULL)
stopifnot(setequal(names(counts)[-1],samples$title), !anyDuplicated(names(counts)),
          identical(names(counts)[1],"GENE"))
ids <- counts$GENE
nonunique <- duplicated(ids) | duplicated(ids, fromLast=TRUE) | is.na(ids) | ids==""
m <- as.matrix(counts[!nonunique, epi$title, with=FALSE])
rownames(m) <- ids[!nonunique]
rm(counts)
stopifnot(all(is.finite(m)),min(m)>=0)
n.input <- nrow(m)
library.sizes <- colSums(m)
detected <- Reduce("|", lapply(unique(epi$group), function(g) {
    rowMeans(m[,epi$group==g,drop=FALSE] >= 10) >= 0.25
}))
# Estimated counts are fractional length-scaled estimates. DESeq2 requires integer counts.
raw <- m[detected,, drop=FALSE]
dds <- DESeqDataSetFromMatrix(round(raw), data.frame(row.names=epi$title), design=~1)
dds <- estimateSizeFactors(dds)
z <- assay(varianceStabilizingTransformation(dds, blind=TRUE, fitType="parametric"))
reportable <- apply(z,1,function(v) all(is.finite(v)) && min(diff(sort(v)))>1e-6)
eligible <- rownames(z)[reportable]
rp <- read_excel(input("41588_2026_2714_MOESM3_ESM.xlsx"),sheet="ST1_RPs",col_names=FALSE)
rp <- as.character(rp[[1]][-c(1,2)])
stopifnot(length(rp)==1835, !anyNA(rp), !anyDuplicated(rp))
r <- head(rp[rp %in% eligible],64)
# Omit any reference-network membership criteria when choosing the benchmark input.
# Maximize expression variability in the 2,048 target genes, with symbol as a deterministic tie break.
mad <- apply(z[eligible,,drop=FALSE],1,mad)
new <- setdiff(names(mad)[order(-mad, names(mad), method="radix")],r)
genes <- c(r,head(new,2048))
stopifnot(length(r)==64,length(genes)==2112)
options(digits=17,scipen=500)
write.table(data.frame(gene=genes,z[genes,,drop=FALSE],check.names=FALSE),
            file.path(out,"expression.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
writeLines(r,file.path(out,"regulators.txt"))
reg <- readRDS(input("CUMC-Enet.rds"))
stopifnot(inherits(reg,"regulon"),!anyDuplicated(names(reg)))
edges <- rbindlist(lapply(names(reg),function(r){
    v <- reg[[r]]
    stopifnot(length(v$tfmode)==length(v$likelihood), !anyDuplicated(names(v$tfmode)),
              all(is.finite(v$tfmode)),all(is.finite(v$likelihood)))
    data.table(regulator=r,target=names(v$tfmode),tfmode=as.numeric(v$tfmode),likelihood=as.numeric(v$likelihood))
}))
fwrite(edges[regulator %in% r & target %in% genes & regulator!=target],file.path(out,"published-edges.tsv"),sep="\t")
write_json(list(source_rows=length(ids),excluded_nonunique_or_blank_rows=sum(nonunique),
    epithelial_sample_columns=length(library.sizes),batch_sheet_samples=nrow(batch),all_series_samples=nrow(samples),all_series_subjects=uniqueN(samples$patient),
    epithelial_subjects=uniqueN(epi$patient),epithelial_profiles_by_group=as.list(table(epi$group)),
    minimum_library_size=min(library.sizes),maximum_library_size=max(library.sizes),
    after_detection=sum(detected),distinct_rank_eligible=length(eligible),eligible_table1_regulators=sum(rp %in% eligible),
    tested_regulators=length(r),tested_genes=length(genes),ordered_nonself_pairs=length(r)*(length(genes)-1),
    selected_regulators_in_deposit=sum(r %in% names(reg)),selected_gene_targets_in_deposit=sum(genes %in% edges$target),
    deposited_regulators=length(reg),deposited_distinct_targets=uniqueN(edges$target),deposited_edges=nrow(edges),
    deposited_regulons_over50=sum(lengths(lapply(reg,"[[","tfmode"))>50L),
    minimum_selected_gap=min(apply(z[genes,,drop=FALSE],1,function(v)min(diff(sort(v))))),
    R=as.character(getRversion()),DESeq2=as.character(packageVersion("DESeq2")),
    method=">=10 estimated counts in >=25% of at least one epithelial group; round to integer, DESeq2 default ratio size factors, blind VST. Require minimum within-gene rank gap >1e-6. First 64 eligible regulators in ST1, next 2,048 eligible genes by descending MAD with radix symbol tie breaking. All 242 public epithelial profiles used. Clinical treatment history unavailable."),
    "PREPARATION.json")
