# Run SHA-checked R016 notebook and Bioconductor 3.19 code on prepared inputs.
a <- commandArgs(TRUE)
src <- a[1]
options(digits=17)
tab <- function(name) read.delim(paste0(name,".tsv"),colClasses="character",na.strings=NULL)
bg <- tab("universe")$gene
terms <- tab("terms")
sets <- split(terms$gene,terms$term)
query <- tab("queries")
groups <- split(query$gene,query$group)
if (a[2]=="ritan") {
    txt <- readLines(file.path(src,"06_Enrichment_MonogenicDysplasias.Rmd"),warn=FALSE)
    start <- grep("^enrichment_symbols <- function",txt)
    end <- min(which(seq_along(txt)>start & txt=="}"))
    stopifnot(length(start)==1L,is.finite(end))
    eval(parse(text=txt[start:end]))
    active_genesets <- sets
    result <- lapply(names(groups),function(g) {
        x <- enrichment_symbols(groups[[g]],all_symbols=bg)
        data.frame(group=g,term=x$name,hits=x$n,term_size=x$n.set,p=x$p,
                   p_bonferroni=x$q,
                   genes=x$genes)
    })
    # The second correction acts across groups for each term.
    ans <- do.call(rbind,result)
    ans$p_final <- ave(ans$p_bonferroni,ans$term,FUN=function(x) p.adjust(x,"bonferroni"))
} else {
    for (f in c("classes.R","dbuild.R","enricher.R","pathway.R","pi0est.R","lfdr.R","qvalue.R"))
        source(file.path(src,f))
    # Use the supplied snapshot in place of a live annotation database.
    get_Reactome_DATA <- function(organism) {
        stopifnot(organism=="mouse")
        build_Anno(terms,data.frame(id=names(sets),description=names(sets)))
    }
    getDb <- function(organism) NULL  # unused when readable=FALSE
    result <- lapply(names(groups),function(g) {
        obj <- enrichPathway(gene=groups[[g]],organism="mouse",pAdjustMethod="bonferroni",
                            pvalueCutoff=0.05,qvalueCutoff=0.05,universe=bg)
        x <- obj@result
        selected <- get_enriched(obj)@result$ID
        data.frame(group=g,term=x$ID,hits=x$Count,term_size=sub("/.*","",x$BgRatio),
                   draws=sub(".*/","",x$GeneRatio),population=sub(".*/","",x$BgRatio),
                   p=x$pvalue,p_bonferroni=x$p.adjust,p_final=x$p.adjust,qvalue=x$qvalue,
                   fold_enrichment=x$FoldEnrichment,genes=x$geneID,significant=x$ID %in% selected)
    })
    ans <- do.call(rbind,result)
}
write.table(ans,"reference.tsv",sep="\t",row.names=FALSE,quote=FALSE)
