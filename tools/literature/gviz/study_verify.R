suppressPackageStartupMessages(library(Gviz))
args=commandArgs(TRUE); p=args[1]; dir=args[2]; mode=args[3]; destination=args[4]
wanted=read.delim(file.path(p,"tracks.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
pack=readRDS(file.path(dir,"results/track-objects.rds"))
read_t=function(x) read.delim(file.path(p,x),check.names=FALSE,stringsAsFactors=FALSE)
gene_fields=function(x) {
  g=ranges(x)
  data.frame(chrom=as.character(seqnames(g)),start=start(g),end=end(g),strand=as.character(strand(g)),
       gene=gene(x),transcript=transcript(x),exon=exon(x),symbol=symbol(x),feature=feature(x))
}
compact=function(x) data.frame(chrom=as.character(seqnames(x)),start=start(x),end=end(x),strand=as.character(strand(x)))
if(mode=="p153") {
 suppressPackageStartupMessages(library(GenomicInteractions))
 src=readRDS(file.path(p,"source-objects.rds"))
 stopifnot(length(src)==length(pack),length(pack)==nrow(wanted))
 stopifnot(identical(gene_fields(src[[2]]),gene_fields(pack[[2]])),nrow(gene_fields(src[[2]]))==nrow(read_t("genes.tsv")))
 arc_rows=0; dyes=character()
 for(i in which(wanted$kind=="p153-links")) {
    a=src[[i]]; b=pack[[i]]
    x=a@giobject; y=b@giobject
    original_scores=read_t(wanted$file[i])$score
    for (side in c('first','second')) stopifnot(identical(compact(anchors(x,side)),compact(anchors(y,side))))
    stopifnot(identical(as.numeric(mcols(x)$anchor1.score),sort(original_scores)),
              identical(as.numeric(mcols(x)$anchor1.score),as.numeric(mcols(y)$anchor1.score)),
              identical(mcols(x)$fdr,mcols(y)$fdr),identical(mcols(x)$counts,mcols(y)$counts))
    for(par in c('interaction.dimension','interaction.measure','col.interactions','col.anchors.line','col.anchors.fill','plot.outside'))
        stopifnot(identical(unname(displayPars(a,par)),unname(displayPars(b,par))))
    dyes=c(dyes,displayPars(b,"col.interactions"));arc_rows=arc_rows+length(x)
 }
 writeLines(dyes,file.path(p,"checked-colors.txt"))
 result=list(release="1.46.1",original_GenomicInteractions="1.36.0",all_gene_features_equal=TRUE,
    nonempty_scored_tracks=sum(wanted$kind=="p153-links"),qualifying_links=arc_rows,all_anchors_strands_scores_counts_fdr_and_colors_equal=TRUE,
    raw_reference_gene_features=nrow(gene_fields(src[[2]])),reference_genes=nrow(unique(gene_fields(src[[2]])['gene'])))
} else {
 src=readRDS(file.path(p,"direct-objects.rds"))[[1]]
 wrap=pack[[1]]
 stopifnot(identical(compact(ranges(src)),compact(ranges(wrap))))
 s=src@trackList; v=wrap@trackList
 stopifnot(identical(vapply(s,class,""),vapply(v,class,"")))
 stopifnot(identical(compact(ranges(s[[2]])),compact(ranges(v[[2]]))))
 left=gene_fields(s[[3]]);right=gene_fields(v[[3]])
 missing_exon=is.na(left$exon)
 stopifnot(identical(left,right),identical(is.na(left$exon),is.na(right$exon)),
           nrow(left)==nrow(read_t("genes.tsv")))
 result=list(release="1.38.4",track_classes_figure_order_identical=TRUE,all_annotation_and_highlight_ranges_equal=TRUE,
            all_gene_features_equal=TRUE,all_gene_geometry_and_nonmissing_identifiers_equal=TRUE,original_missing_exon_ids=sum(missing_exon),
            typed_missing_exon_identifiers_preserved=sum(is.na(right$exon)),reference_transcript_features=nrow(left),distinct_transcripts=length(unique(left$transcript)))
}
jsonlite::write_json(result,destination,pretty=TRUE,auto_unbox=TRUE)
