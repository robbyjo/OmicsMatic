# Numerical reference for DEXSeq 1.58.0 and the published P201 isoform-fraction reductions.
# Arguments: count-file manifest, matching flattened GFF, airway abundance matrix, new output directory.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4, packageVersion("DEXSeq")=="1.58.0", !dir.exists(args[4]))
dir.create(args[4],recursive=TRUE)
options(digits=17)
tab <- function(x,name) write.table(x,file.path(args[4],name),sep="\t",row.names=FALSE,quote=FALSE)
f <- read.delim(args[1],check.names=FALSE)
sampleData <- data.frame(condition=factor(ifelse(startsWith(f$sample_id,"untreated"),"untreated","treated")),row.names=f$sample_id)
d <- DEXSeqDataSetFromHTSeq(as.character(f$path),sampleData,flattenedfile=args[2])
d <- estimateSizeFactors(d)
id <- data.frame(gene_id=as.character(groupIDs(d)),feature_id=as.character(featureIDs(d)))
this <- featureCounts(d)
others <- counts(d)[,colData(d)$exon=="others",drop=FALSE]
colnames(others) <- f$sample_id
stopifnot(identical(colnames(this),as.character(f$sample_id)))
tab(cbind(id,this),"counts.tsv")
tab(cbind(id,others),"other-counts.tsv")
tab(cbind(id,featureCounts(d,normalized=TRUE)),"normalized-counts.tsv")
tab(cbind(id,exonBaseMean=mcols(d)$exonBaseMean,exonBaseVar=mcols(d)$exonBaseVar),"feature-summary.tsv")
tab(data.frame(sample_id=f$sample_id,sizeFactor=sizeFactors(d)[seq_len(nrow(f))]),"size-factors.tsv")
gr <- rowRanges(d)
tab(cbind(id,chromosome=as.character(seqnames(gr)),start=start(gr),end=end(gr),strand=as.character(strand(gr)),
          transcripts=vapply(mcols(d)$transcripts,paste,collapse="+",FUN.VALUE=character(1))),"ranges.tsv")

# The study runs isoformToIsoformFraction, which rounds within-gene ratios to four decimal places,
# followed by round(...,3) and rowMeans(...,na.rm=TRUE) in IST_DEX. The two airway profiles are one donor.
a <- read.delim(args[3],check.names=FALSE)
x <- as.matrix(a[,c("SRR1039508","SRR1039509")])
total <- rowsum(x,a$gene_id,reorder=FALSE)
frac <- round(round(x/total[match(a$gene_id,rownames(total)),,drop=FALSE],4),3)
tab(cbind(a[,1:2],frac),"airway-fractions.tsv")
tab(cbind(a[,1:2],IF1=frac[,1],IF2=frac[,2],IF_overall=rowMeans(frac,na.rm=TRUE),dIF=frac[,2]-frac[,1]),"airway-usage.tsv")
