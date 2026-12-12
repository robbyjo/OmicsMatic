# Run the user's pinned original HPRep matrix and SCC functions without reimplementing the statistic.
# Rscript fixed_reference.R <HPRep.R> <samples.tsv> <resolution> <range> <chromosomes> <h> <new.tsv>
# Optional extra arguments: <sample1> <sample2> <new-strata.tsv> for a single pair across all union anchors.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(7,10), !file.exists(args[7]))
with_strata <- length(args)==10
if (with_strata) stopifnot(!file.exists(args[10]),args[8]!=args[9])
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
chosen <- if (with_strata) match(args[8:9],manifest$sample) else seq_len(nrow(manifest))
stopifnot(all(!is.na(chosen)),length(chosen)>=2)
contacts <- lapply(manifest$normalized[chosen],function(f) {
    as.data.frame(data.table::fread(locate(f),header=TRUE))
})
pairs <- combn(seq_along(chosen),2)
diagnostics <- list()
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
        a_name <- manifest$sample[chosen[a]]
        b_name <- manifest$sample[chosen[b]]
        result[[length(result)+1L]] <- data.frame(sample1=a_name,sample2=b_name,
            chromosome=chr,anchor_rows=length(starts),scc=score)
        if (with_strata) {
            half <- n_bins/2
            for (k in seq_len(half)) {
                columns <- c(half-k+1L,half+k)
                x <- as.vector(smooth[[a]][,columns,drop=FALSE])
                y <- as.vector(smooth[[b]][,columns,drop=FALSE])
                active <- x!=0 | y!=0
                x <- x[active]
                y <- y[active]
                n <- length(x)
                pearson <- if (n>1) stats::cor(x,y) else NA_real_
                weight <- if (n>0) n*sqrt((sum(x^2)/n-mean(x)^2)*(sum(y^2)/n-mean(y)^2)) else NA_real_
                diagnostics[[length(diagnostics)+1L]] <- data.frame(sample1=a_name,sample2=b_name,
                    chromosome=chr,distance_bp=k*resolution,retained_entries=n,pearson=pearson,
                    weight_before_normalization=weight)
            }
        }
    }
}
options(digits=17)
write.table(do.call(rbind,result),args[7],sep="\t",quote=FALSE,row.names=FALSE)
if (with_strata) write.table(do.call(rbind,diagnostics),args[10],sep="\t",quote=FALSE,row.names=FALSE)
