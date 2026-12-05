# Reconstruct the published chromosome, inversion and transcript layers of Figure 5F.
suppressPackageStartupMessages(library(Gviz))
args=commandArgs(TRUE);root=args[1];p=file.path(root,"tracks","p227")
lines=readLines(file.path(root,"original","P227-gviz.Rmd"))
db <- txdbmaker::makeTxDbFromGFF(file.path(p,"original.gtf"),format="gtf")
tr <- GeneRegionTrack(db,chromosome="chr3",genome="hg38",name="Transcripts")
r <- ranges(tr)

d <- data.frame(chrom=as.character(seqnames(r)),start=start(r),end=end(r),strand=as.character(strand(r)),
   gene=gene(tr),transcript=transcript(tr),exon=exon(tr),symbol=symbol(tr),feature=feature(tr),check.names=FALSE)
write.table(d,file.path(p,"genes.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="")

txdb=db
gene_range=subset(GenomicFeatures::genes(txdb),gene_id=="ENSG00000114547.10")
stopifnot(length(gene_range)==1)
eval(parse(text=lines[717:722]))
# The original joined participant table is restricted. Only the figure's
# published interval and public annotation coordinates enter these three tracks.
vrnt_features_df=data.frame(vrnt_id=vrnt_id,gene_id=misexp_gene_id,rna_id=rna_id,
    gene_start=start(gene_range),gene_end=end(gene_range),sv_start=125966617L,sv_end=125980782L,
    chr="chr3",SVTYPE="INV",TPM=NA_real_,Consequence=NA_character_)
gen="hg38";panel_title_col="#3A3A3A";inv_col="#48C7FF";bkgrnd_title_col="white"
options(ucscChromosomeNames=FALSE)
eval(parse(text=lines[717:800]))
saveRDS(list(combined_tracks),file.path(p,"direct-objects.rds"))
pdf(file.path(p,"direct-plot.pdf"),width=6,height=2.5,useDingbats=FALSE)
eval(parse(text=lines[807:819]))
dev.off()
