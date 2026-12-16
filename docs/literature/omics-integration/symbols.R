suppressPackageStartupMessages(library(org.Hs.eg.db))
input <- data.frame(gene=c("ENSG00000141510","ENSG00000139618","ENSG00000012048","ENSG00000141510","ENSG00000141510.1","ENS_UNMAPPED"),padj=c(.002,.2,.55,.99,.4,.03))
write.table(input,"dge.tsv",sep="\t",quote=FALSE,row.names=FALSE)
tab <- AnnotationDbi::select(org.Hs.eg.db,keys=input$gene,columns="SYMBOL",keytype="ENSEMBL")
input$ensembl <- input$gene
input$gene <- tab$SYMBOL[match(input$ensembl,tab$ENSEMBL)]
input$gene[is.na(input$gene)] <- "Unknown"
write.table(input,"symbols.ref",sep="\t",quote=FALSE,row.names=FALSE)
print(input)
