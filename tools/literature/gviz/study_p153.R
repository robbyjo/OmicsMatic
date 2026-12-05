# Reconstruct the score-bearing layers with the exact authors’ functions.
suppressPackageStartupMessages(library(Gviz))
suppressPackageStartupMessages(library(GenomicInteractions))
args=commandArgs(TRUE);root=args[1];p=file.path(root,"tracks","p153")
source_expr=parse(file.path(root,"original","study-genes.R")); model=Filter(function(e) is.call(e)&&identical(e[[1]],as.name("<-"))&&identical(e[[2]],as.name("make_enhancer_locus_plots")),as.list(source_expr))[[1]][[3]]
statements=as.list(model[[3]])[-1]
for (v in c("scale_arc_width","scale_arc_color","make_expanded_tracks")) {
    e=Filter(function(i) is.call(i)&&identical(i[[1]],as.name("<-"))&&identical(i[[2]],as.name(v)),statements)[[1]]
    eval(e,envir=.GlobalEnv)
}
inc=Filter(function(e) is.call(e) && identical(e[[1]],as.name("if")) && grepl("length\\(pred_scores\\) > 0",deparse(e[[2]])),as.list(body(make_expanded_tracks)))[[1]]
rows=read.delim(file.path(p,"tracks.tsv")); rows=rows[rows$kind=="p153-links",]
gtss=as.integer(readLines(file.path(p,"gene_tss.txt"),warn=FALSE))
out=list()
for(i in seq_len(nrow(rows))) {
 d=read.delim(file.path(p,rows$file[i])); locus_chr="chr1";locus_start=158605000L;locus_end=158702000L
 biosample_name=rows$name[i];param_scale_arc_color=TRUE;param_scale_arc_width=TRUE;e2g_threshold=.177
 pred_scores=GRanges(d$chrom,IRanges(d$start,d$end),score=d$score)
 gene_tss=GRanges(locus_chr,IRanges(gtss,gtss),strand=readLines(file.path(p,"gene_strand.txt"),n=1L))
 return_tracks=list();eval(inc)
 out[[i]]=return_tracks[[1]]
 cat(class(out[[i]]),slotNames(out[[i]]),"\n")
}
d=read.delim(file.path(p,"genes.tsv"));names(d)[1]="chromosome";genes=GeneRegionTrack(d,chromosome="chr1",genome="hg38",name="Genes",collapseTranscripts="meta",transcriptAnnotation="symbol")
tracks=c(list(GenomeAxisTrack(),genes),out)
saveRDS(tracks,file.path(p,"source-objects.rds"))
pdf(file.path(p,"source-plot.pdf"),width=9,height=6,useDingbats=FALSE)
plotTracks(tracks,chromosome=locus_chr,from=locus_start,to=locus_end)
dev.off()
