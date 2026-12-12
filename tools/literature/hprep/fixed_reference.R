# Run the user's pinned original HPRep matrix and SCC functions without reimplementing the statistic.
# Rscript fixed_reference.R <original HPRep.R> <samples.tsv> <resolution> <range> <chromosomes> <h> <new.tsv>
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==7, !file.exists(args[7]))
need <- c("get_anchor_pair_counts","generate_contact_matrix","matrix_smooth","hicrep")
original <- new.env(parent=baseenv())
original$cor <- stats::cor
for (expr in parse(args[1])) {
    if (is.call(expr) && as.character(expr[[1]]) %in% c("=","<-") &&
        as.character(expr[[2]])[1] %in% need) eval(expr,envir=original)
}
stopifnot(all(vapply(need,exists,logical(1),envir=original,inherits=FALSE)))
manifest <- read.delim(args[2],stringsAsFactors=FALSE)
resolution <- as.integer(args[3])
n_bins <- 2*as.integer(args[4])/resolution
h <- as.integer(args[6])
locate <- function(x) if (startsWith(x,"/")) x else file.path(dirname(args[2]),x)
anchors <- lapply(manifest$anchors,function(f) read.table(locate(f),header=TRUE))
contacts <- lapply(manifest$normalized,function(f) {
    as.data.frame(data.table::fread(locate(f),header=TRUE))
})
pairs <- combn(seq_len(nrow(manifest)),2)
result <- list()
chromosomes <- if (startsWith(args[5],"chr")) strsplit(args[5],",",fixed=TRUE)[[1]] else {
    paste0("chr",seq_len(as.integer(args[5])))
}
for (chr in chromosomes) {
    merged <- do.call(rbind,lapply(anchors,function(x) x[x$chr==chr,,drop=FALSE]))
    starts <- sort(unique(merged)[,2])
    smooth <- lapply(contacts,function(x) {
        original$matrix_smooth(original$generate_contact_matrix(
            x[x$Chr==chr,2:6,drop=FALSE],starts,resolution,n_bins),h)
    })
    for (p in seq_len(ncol(pairs))) {
        a <- pairs[1,p]
        b <- pairs[2,p]
        score <- original$hicrep(smooth[[a]],smooth[[b]],n_bins)
        result[[length(result)+1L]] <- data.frame(sample1=manifest$sample[a], sample2=manifest$sample[b],
            chromosome=chr,anchor_rows=length(starts),scc=score)
    }
}
options(digits=17)
write.table(do.call(rbind,result),args[7],sep="\t",quote=FALSE,row.names=FALSE)
