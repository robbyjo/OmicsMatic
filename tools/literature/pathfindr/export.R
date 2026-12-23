#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Export the archived pathfindR.data 1.1.2 release to plain user-owned inputs.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2L])) stop("Supply pathfindR.data directory and a new folder")
source_dir <- normalizePath(args[1L], mustWork = TRUE)
out <- args[2L]
stopifnot(dir.create(out))
options(stringsAsFactors = FALSE)
load(file.path(source_dir, "R/sysdata.rda"))
for (name in c("kegg_genes","kegg_descriptions","reactome_genes","reactome_descriptions",
               "go_all_genes","RA_input")) {
  stopifnot(identical(load(file.path(source_dir, "data", paste0(name, ".rda"))), name))
}
a <- biogrid_adj_list
stopifnot(length(a) == 18237, sum(lengths(a)) == 599271)
edges <- paste(toupper(rep(names(a), lengths(a))), "pp", toupper(unlist(a, use.names = FALSE)), sep = "\t")
writeLines(edges, file.path(out, "biogrid.sif"))
gmt <- function(id, groups, labels) {
  keep <- lengths(groups) > 0
  groups <- groups[keep]
  text <- unname(labels[names(groups)])
  stopifnot(!anyDuplicated(names(groups)), !anyNA(text), !anyNA(unlist(groups)))
  lines <- paste(names(groups), text, vapply(groups, paste, "", collapse = "\t"), sep = "\t")
  stopifnot(!any(grepl("[\r\n]", lines)))
  writeLines(enc2utf8(lines), file.path(out, paste0(id,".gmt")), useBytes = TRUE)
}
gmt("KEGG", kegg_genes, kegg_descriptions)
gmt("Reactome", reactome_genes, reactome_descriptions)
go <- GO_all_terms_df[GO_all_terms_df$Category == "Process", ]
gmt("GO-BP", go_all_genes[go$GO_ID], setNames(go$GO_term, go$GO_ID))
RA_input$logFC <- sprintf("%.17g", RA_input$logFC)
RA_input$adj.P.Val <- sprintf("%.17g", RA_input$adj.P.Val)
write.table(RA_input, file.path(out, "RA.tsv"), quote = FALSE, row.names = FALSE, sep = "\t")
