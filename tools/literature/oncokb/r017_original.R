# Genuine SelectSim 0.0.1.3 functions with an invented lookup and synthetic, nonhuman identifiers.
args <- commandArgs(trailingOnly=TRUE);stopifnot(length(args)==1)
setwd(args[1]);suppressPackageStartupMessages(library(reshape2));source("gam_utils.r")
dir.create("control",showWarnings=FALSE);dir.create("oracle",showWarnings=FALSE)
write_tab <- function(x,f) write.table(x,f,sep="\t",row.names=FALSE,quote=FALSE,na="NA")
genes <- c("G2","G1","G3","G4")
catalog <- data.frame(gene=c("G1","G2","OUT","G1"),mut=c("V7","R5","S2","V7"))
meta <- data.frame(SAMPLE_ID=c("s9","s8","s7","s6","s5","s4","s3","s2","s1","s0","none"),
     CENTER=c(rep("C1",7),rep("C2",3),"C3"),SEQ_ASSAY_ID=c(rep("P-A",7),rep("P-B",3),"P-C"))
panels <- data.frame(SEQ_ASSAY_ID=c(rep("P-A",3),rep("P-B",3),"P-C"),
                     Hugo_Symbol=c("G1","G2","G4","G2","G3","G1","G4"))
conseq <- c("Silent","Splice_Region","Missense_Mutation","Missense_Mutation","Missense_Mutation","Novel_Class",
    "In_Frame_Ins","Nonsense_Mutation","Intron","5'Flank","Missense_Mutation","Frame_Shift_Del","Missense_Mutation",
    "Splice_Site","Missense_Mutation","Missense_Mutation","Silent","Missense_Mutation","Nonsense_Mutation")
d <- data.frame(Tumor_Sample_Barcode=c("s0","s1","s8","s8","s8","s7","s6","s5","s4","s3","s2","s9","s9","s9","s8","s8","s5","other","other"),
    Hugo_Symbol=c("G1","G2","G1","G1","G1","OUT","G4","OUT","G1","G1","G2","G2","G2","G1","G1","G1","G2","G1","G2"),
    Variant_Classification=conseq,HGVSp_Short=c("p.V7M","","p.V7E","p.V7M","p.V7M","p.S2T","p.R5V","p.K9*",
       "p.V7C","p.V7D","p.R5D","","p.R5S","p.V7D","p.V7*","p.V7del","p.R5A","p.V7A",""))
write_tab(meta,"control/samples.tsv");write_tab(panels,"control/panels.tsv");write_tab(data.frame(gene=genes),"control/genes.tsv")
write_tab(catalog,"control/catalogue.tsv");write_tab(d,"control/maf.tsv")
d <- d[d$Tumor_Sample_Barcode %in% meta$SAMPLE_ID,];d$sample <- d$Tumor_Sample_Barcode;samples<-unique(d$sample)
types <- list(ignore=c("Silent","Intron","RNA","3'UTR","5'UTR","5'Flank","3'Flank","IGR"),
  truncating=c("Frame_Shift_Del","Frame_Shift_Ins","In_Frame_Del","In_Frame_Ins","Nonsense_Mutation","Nonstop_Mutation","Splice_Region","Splice_Site","Translation_Start_Site"),
  missense="Missense_Mutation")
schema <- list(column=list(gene="Hugo_Symbol",mutation.type="Variant_Classification"),mutation.type=types)
maf_genes <- filter_maf_gene.name(d,genes=genes,gene.col="Hugo_Symbol")
tr <- filter_maf_truncating(maf_genes,genes="INTENTIONALLY_UNUSED",schema)
valid <- filter_maf_schema(d,schema=schema,column="mutation.type",values=types$ignore,inclusive=FALSE)
valid$fixed <- gsub("[A-Z]*$","",substr(valid$HGVSp_Short,3,1000))
hot <- filter_maf_mutations(valid,catalog,maf.col=c("Hugo_Symbol","fixed"),values.col=c("gene","mut"))
gam <- function(x) maf2gam(x,sample.col="sample",gene.col="Hugo_Symbol",value.var="Variant_Classification",
     samples=samples,genes=genes,fun.aggregate=length,binarize=TRUE,fill=0)
m <- gam(hot);t <- gam(tr)
for (i in seq_along(unique(meta$SEQ_ASSAY_ID))) {
    panel <- unique(meta$SEQ_ASSAY_ID)[i];sub <- intersect(rownames(m),meta$SAMPLE_ID[meta$SEQ_ASSAY_ID==panel])
    g <- intersect(genes,panels$Hugo_Symbol[panels$SEQ_ASSAY_ID==panel])
    for(k in c("missense","truncating")){
        y <- if(k=="missense") m else t
        write_tab(data.frame(sample=sub,as.data.frame(y[sub,g,drop=FALSE]*1L,check.names=FALSE)) ,
           sprintf("oracle/panel-%03d-%s.tsv",i,k))
    }
}
out <- data.frame(sample=samples,missense_rows=sapply(samples,function(x)sum(d$sample==x & d$Variant_Classification=="Missense_Mutation")),
                truncating_rows=sapply(samples,function(x)sum(d$sample==x & d$Variant_Classification %in% types$truncating)))
write_tab(out,"oracle/tmb.tsv")
