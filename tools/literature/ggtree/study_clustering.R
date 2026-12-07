# Independent complete pair-distance check for the later HPRC MUC5B reconstruction.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
rows <- read.delim(file.path(args[1],"distances.tsv"),stringsAsFactors=FALSE)
ids <- sort(unique(c(rows$first,rows$second)))
distances <- matrix(0,length(ids),length(ids),dimnames=list(ids,ids))
pairs <- cbind(match(rows$first,ids),match(rows$second,ids))
stopifnot(nrow(rows)==choose(length(ids),2), !anyDuplicated(rows[c("first","second")]))
distances[pairs] <- distances[pairs[,2:1]] <- rows$normalized_distance
r_tree <- hclust(as.dist(distances),method="average")
r_dist <- as.matrix(cophenetic(r_tree))[ids,ids]
study_tree <- ape::read.tree(file.path(args[1],"tree.nwk"))
plotted_dist <- ape::cophenetic.phylo(study_tree)[ids,ids]
diff <- abs(r_dist-plotted_dist)[upper.tri(distances)]
jsonlite::write_json(list(method="R stats::hclust average linkage vs pairwise patristic distances of the plotted SciPy average-linkage tree",
                         pairs=length(diff),within_1e_12=sum(diff<=1e-12),above_1e_12=sum(diff>1e-12),
                         maximum_absolute_difference=max(diff),median_absolute_difference=median(diff)),
                     args[2],auto_unbox=TRUE,digits=NA,pretty=TRUE)
