# Re-execute the GENIE notebook's filtering and casting with measured MAF data.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, args[2] %in% c("forward","forward-cup"))
setwd(args[1]);source("gam_utils.r");suppressPackageStartupMessages(library(reshape2))
src <- args[2]; dst <- paste0("oracle-",src);dir.create(dst,showWarnings=FALSE)
read_input <- function(name) read.delim(file.path(src,paste0(name,".tsv")),check.names=FALSE,stringsAsFactors=FALSE,quote="",comment.char="")
write_tab <- function(x,file) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
d <- read_input("maf");meta <- read_input("samples");panels <- read_input("panels")
genes <- read_input("genes")$gene;catalog <- read_input("catalogue")
d <- d[d$Tumor_Sample_Barcode %in% meta$SAMPLE_ID,];d$sample <- d$Tumor_Sample_Barcode
samples <- unique(d$sample)
types <- list(ignore=c("Silent","Intron","RNA","3'UTR","5'UTR","5'Flank","3'Flank","IGR"),
  truncating=c("Frame_Shift_Del","Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins","Nonsense_Mutation","Nonstop_Mutation","Splice_Region","Splice_Site","Translation_Start_Site"),missense="Missense_Mutation")
schema <- list(column=list(gene="Hugo_Symbol",mutation.type="Variant_Classification"),mutation.type=types)
tr <- filter_maf_truncating(filter_maf_gene.name(d,genes=genes,gene.col="Hugo_Symbol"),genes="unused",schema)
valid <- filter_maf_schema(d,schema=schema,column="mutation.type",values=types$ignore,inclusive=FALSE)
valid$fixed <- gsub("[A-Z]*$","",substr(valid$HGVSp_Short,3,1000))
hot <- filter_maf_mutations(valid,catalog,maf.col=c("Hugo_Symbol","fixed"),values.col=c("gene","mut"))
gam <- function(z) maf2gam(z,sample.col="sample",gene.col="Hugo_Symbol",value.var="Variant_Classification",samples=samples,genes=genes,fun.aggregate=length,binarize=TRUE,fill=0)
m <- gam(hot);t <- gam(tr)
for(i in seq_along(unique(meta$SEQ_ASSAY_ID))){
    panel <- unique(meta$SEQ_ASSAY_ID)[i];sub <- intersect(rownames(m),meta$SAMPLE_ID[meta$SEQ_ASSAY_ID==panel])
    g <- intersect(genes,panels$Hugo_Symbol[panels$SEQ_ASSAY_ID==panel])
    for(k in c("missense","truncating")){
        y <- if (k=="missense") m else t
        write_tab(data.frame(sample=sub,as.data.frame(y[sub,g,drop=FALSE]*1L,check.names=FALSE),check.names=FALSE),file.path(dst,sprintf("panel-%03d-%s.tsv",i,k)))
    }
}
tally <- function(mask) as.integer(table(factor(d$sample[mask],levels=samples)))
write_tab(data.frame(sample=samples,missense_rows=tally(d$Variant_Classification=="Missense_Mutation"),truncating_rows=tally(d$Variant_Classification %in% types$truncating)),file.path(dst,"tmb.tsv"))
