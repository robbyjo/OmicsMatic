# Compare a seven-taxon refit against the six-isolate projection of the published diagram.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
suppressPackageStartupMessages(library(ape))
diagram <- jsonlite::fromJSON(args[2L])
out <- args[3L]
tree <- read.tree(args[1L])
labels <- c("Bg131", "Bg2C6", "Bg2H3", "BgF5_2", "BgD5_2", "BgG5_1")
stopifnot(setequal(tree$tip.label, c(labels, "VPI_5482")))
tree <- root(tree, outgroup="VPI_5482", resolve.root=TRUE)
projected <- drop.tip(tree, "VPI_5482", collapse.singles=TRUE)
reference <- read.tree(text=diagram$cultured_isolate_projection)
stopifnot(is.rooted(projected), setequal(reference$tip.label, labels))
clades <- function(tr) {
    n <- Ntip(tr)
    below <- function(node) {
        if (node <= n) return(tr$tip.label[node])
        children <- tr$edge[tr$edge[,1] == node, 2]
        unlist(lapply(children, below), use.names=FALSE)
    }
    sets <- lapply(unique(tr$edge[,1]), below)
    sort(vapply(Filter(function(x) length(x) > 1L && length(x) < n, sets),
                function(x) paste(sort(x), collapse=","), character(1)))
}
observed <- clades(projected)
expected <- clades(reference)
pairs <- subset(diagram$distances, a %in% labels & b %in% labels)
dist <- cophenetic.phylo(projected)
pairs$refit_distance <- dist[cbind(match(pairs$a, rownames(dist)), match(pairs$b,colnames(dist)))]
pairs$refit_minus_display <- pairs$refit_distance - pairs$displayed_distance
stopifnot(nrow(pairs) == choose(length(labels),2), !anyDuplicated(paste(pairs$a,pairs$b)), all(is.finite(as.matrix(pairs[,3:5]))))
write.table(pairs, file=file.path(out,"private-pair-distances.tsv"), sep="\t",quote=FALSE,row.names=FALSE)
write.tree(projected, file=file.path(out,"private-rooted-six.nwk"),digits=12)
summary <- list(ape_version=as.character(packageVersion("ape")),display_pairs=nrow(pairs),
    rooted_topology_matches=identical(observed,expected),expected_clades=expected,observed_clades=observed,
    matching_nontrivial_clades=length(intersect(observed,expected)),
    mean_absolute_display_difference=mean(abs(pairs$refit_minus_display)),
    max_absolute_display_difference=max(abs(pairs$refit_minus_display)),
    all_15_exact_at_seven_printed_decimals=all(round(pairs$refit_distance,7) == pairs$displayed_distance),
    correlation_pearson=cor(pairs$refit_distance,pairs$displayed_distance),
    correlation_spearman=cor(pairs$refit_distance,pairs$displayed_distance,method="spearman"),
    units="substitutions per site; reference distances estimated from the published PDF scale")
jsonlite::write_json(summary,file.path(out,"private-figure-comparison.json"),auto_unbox=TRUE,pretty=TRUE,digits=16)
