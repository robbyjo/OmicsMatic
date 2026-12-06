#!/usr/bin/env Rscript
# Reproduce oncoEnrichR's two P169 TF/target tables from the publicly released study gene list.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L,4L)) stop("Usage: p169_original.R DATA_DIRECTORY PINNED_R_SOURCE_DIRECTORY NEW_OUTPUT [PUBLISHED_UNION_TSV]")
refs <- normalizePath(args[1]); source_root <- normalizePath(args[2]); out <- args[3]
if (!dir.create(out, recursive = FALSE)) stop("Use a fresh output directory")
files <- c(genedb="genedb_v1.4.2.rds", tftargetdb="tftargetdb_v1.4.2.rds")
expected <- c("b3033c6aff2aeabee08cfb64d5b9a556", "0ebc6e00cce5c5c9014a1b3cb1f3fc30")
stopifnot(identical(unname(tools::md5sum(file.path(refs,files))), expected))
stopifnot(identical(unname(tools::md5sum(file.path(source_root,c("utils.R","tf_targets.R")))),
                    c("c4808fa82ddb2f89f8051b91b1ee728d","3bd6b85524e7f106933941787e5079e8")))
source(file.path(source_root,"utils.R"))
source(file.path(source_root,"tf_targets.R"))
gene_file <- file.path(refs,"41588_2024_1900_MOESM7_ESM.txt")
stopifnot(unname(tools::md5sum(gene_file)) == "61d63ad946847b527ae7711bb7058d8f")
q <- read.delim(gene_file, stringsAsFactors=FALSE,check.names=FALSE)$genename
db <- readRDS(file.path(refs,files["genedb"]))
edges <- readRDS(file.path(refs,files["tftargetdb"]))
stopifnot(length(q)==208L, !anyDuplicated(q))
if (length(args) == 4L) {
  union <- read.delim(args[4],stringsAsFactors=FALSE,check.names=FALSE)$gene
  stopifnot(length(union)==406L, !anyDuplicated(union), all(q %in% union))
  q <- union
}
validated <- validate_query_genes(q, q_id_type="symbol", ignore_id_err=TRUE, genedb=db$all,
                                  transcript_xref=db$transcript_xref)
genes <- unique(validated$found$symbol)
write_tab <- function(x, filename) {
  target <- file.path(out, filename)
  conn <- if (endsWith(filename,".gz")) gzfile(target, "wt") else file(target, "wt")
  on.exit(close(conn))
  write.table(x, conn, sep="\t", eol="\n", na="NA", row.names=FALSE, quote=TRUE, qmethod="double")
}
write_tab(validated$all,"query-resolution.tsv")
write_tab(data.frame(gene=genes),"genes.tsv")
write_tab(db$all[c("symbol","genename","cancer_max_rank")], "gene-db.tsv.gz")
for (collection in c("global","pancancer")) {
  write_tab(edges[[collection]],paste0(collection,"-source.tsv.gz"))
  # The public report calls the graph helper only for pancancer. Use the same helper explicitly on global.
  report <- annotate_tf_targets(genes, db$all, edges, collection, regulatory_min_confidence="D")
  graph <- retrieve_tf_target_network(report)
  write_tab(report,paste0(collection,"-tf-targets.tsv"))
  write_tab(report[report$queryset_overlap %in% paste0(rep(c("TF_","TARGET_"),each=4),rep(LETTERS[1:4],2)),],
            paste0(collection,"-one-endpoint.tsv"))
  write_tab(graph$edges,paste0(collection,"-network-edges.tsv"))
  write_tab(graph$nodes,paste0(collection,"-network-nodes.tsv"))
  print(c(collection,raw_edges=nrow(edges[[collection]]),report_rows=nrow(report),
          both=sum(startsWith(as.character(report$queryset_overlap),"TF_TARGET_")),nodes=nrow(graph$nodes),
          graph_edges=nrow(graph$edges)))
}
print(c(published_input=length(q), original_validated_symbols=length(genes), status=validated$match_status))
print(sessionInfo())
