# Project the publicly released TCGA pancreatic network into the one-network CLI schema.
# The original CC BY-NC-ND data file remains unmodified. Use derived edge tables privately.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Usage: Rscript study_paad.R regulonpaad.rda bulk.tsv NEW_DIRECTORY")
if (file.exists(args[3])) stop("Choose a fresh projection directory")
dir.create(args[3], recursive=FALSE)
out <- function(name) file.path(args[3], name)
data <- new.env(parent=emptyenv())
stopifnot(identical(load(args[1], envir=data), "regulonpaad"))
net <- data$regulonpaad
stopifnot(length(net) == 6056L, sum(vapply(net, function(x) length(x$tfmode), integer(1))) == 520756L)
options(digits=17, scipen=999)
n_tied <- 0L
selected <- lapply(names(net), function(ident) {
  mode <- net[[ident]]$tfmode
  likelihood <- net[[ident]]$likelihood
  targets <- names(mode)
  if (length(mode) != length(likelihood) || anyDuplicated(targets) ||
      any(!is.finite(mode)) || any(!is.finite(likelihood)) || any(likelihood < 0 | abs(mode)>1))
    stop("Unexpected public regulon: ", ident)
  ranks <- order(-likelihood, seq_along(likelihood), method="radix")
  if (length(ranks) > 50L && likelihood[ranks[50]] == likelihood[ranks[51]]) n_tied <<- n_tied+1L
  # Use the archived edge order to break equal-likelihood boundary ties.
  keep <- head(ranks,50L)
  data.frame(network="TCGA_PAAD", regulator=ident, target=targets[keep],
             tfmode=unname(mode[keep]), likelihood=unname(likelihood[keep]), stringsAsFactors=FALSE)
})
edges <- do.call(rbind,selected)
write.table(edges, out("regulon50.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
bulk <- read.delim(args[2],check.names=FALSE,stringsAsFactors=FALSE)
if (anyDuplicated(bulk$gene) || nrow(bulk)!=1835) stop("Expected 1,835 published unique symbols")
suppressPackageStartupMessages(library(org.Hs.eg.db))
if (as.character(packageVersion("org.Hs.eg.db"))!="3.23.1") stop("Use org.Hs.eg.db 3.23.1 for the recorded exact symbol mapping")
mapping <- AnnotationDbi::select(org.Hs.eg.db,keys=bulk$gene,keytype="SYMBOL",columns="ENTREZID")
mapping <- unique(mapping[order(mapping$SYMBOL,mapping$ENTREZID),c("SYMBOL","ENTREZID")])
write.table(mapping, out("symbol-entrez.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="")
txt <- c(paste("regulators",length(net)),paste("source_edges",sum(vapply(net,function(x)length(x$tfmode),integer(1)))),
         paste("pruned_edges",nrow(edges)),paste("regulators_with_ties_across_edge_50",n_tied),
         paste("org.Hs.eg.db",packageVersion("org.Hs.eg.db")),paste("AnnotationDbi",packageVersion("AnnotationDbi")),
         paste("NCBI_Entrez_date",subset(AnnotationDbi::metadata(org.Hs.eg.db),name=="EGSOURCEDATE")$value))
writeLines(txt,out("projection.txt"))
