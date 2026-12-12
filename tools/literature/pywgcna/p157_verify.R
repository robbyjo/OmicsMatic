# Independent base-R check of every paired gene and every available published RNA median.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Supply original RNA TPM .tsv.gz, protein NPX .tsv.gz and Python result directory")
read_matrix <- function(path) {
    con <- gzfile(path, open="rt")
    header <- strsplit(readLines(con, n=1L), "\t", fixed=TRUE)[[1]]
    close(con)
    read.delim(path, check.names=FALSE, stringsAsFactors=FALSE,
               colClasses=c("character", rep("numeric", length(header)-1L)), na.strings=c("", "NA"))
}
rna <- read_matrix(args[1L])
protein <- read_matrix(args[2L])
source_names <- rna[[1L]]
rna_ids <- sub("_.*$", "", source_names)
symbols <- sub("^[^_]+_", "", source_names)
shared <- intersect(names(rna)[-1L], names(protein)[-1L])
genes <- sort(intersect(symbols, protein[[1L]]))
genes <- genes[genes %in% symbols[!duplicated(symbols) & !duplicated(symbols, fromLast=TRUE)]]
out <- args[3L]
scores <- read.delim(file.path(out, "gene-correlations.tsv"), stringsAsFactors=FALSE)
stopifnot(setequal(genes,scores$symbol), !anyDuplicated(scores$symbol))
genes <- scores$symbol
x <- as.matrix(rna[match(genes,symbols),shared,drop=FALSE])
y <- as.matrix(protein[match(genes,protein[[1L]]),shared,drop=FALSE])
n <- rowSums(is.finite(x) & is.finite(y))
rho <- vapply(seq_along(genes),function(i) suppressWarnings(cor(x[i,],y[i,],use="pairwise.complete.obs")),numeric(1L))
stopifnot(all(n==scores$finite_donor_pairs), identical(is.na(rho),is.na(scores$pearson_r)))
r_error <- max(abs(scores$pearson_r-rho),na.rm=TRUE)
stopifnot(r_error < 1e-12)
pub <- read.delim(file.path(out,"published-medians.tsv"),stringsAsFactors=FALSE,na.strings=c("","NA"))
idx <- match(sub("\\..*$", "", pub$source_ensembl_id),rna_ids)
all_medians <- apply(as.matrix(rna[idx,-1L,drop=FALSE]),1L,median,na.rm=TRUE)
shared_medians <- apply(as.matrix(rna[idx,shared,drop=FALSE]),1L,median,na.rm=TRUE)
stopifnot(identical(unname(is.na(all_medians)),is.na(pub$all_1019_donor_median)),
          identical(unname(is.na(shared_medians)),is.na(pub$matched_998_donor_median)))
m_error <- max(abs(all_medians-pub$all_1019_donor_median),abs(shared_medians-pub$matched_998_donor_median),na.rm=TRUE)
stopifnot(m_error < 1e-12)
writeLines(sprintf("shared_donors\tgene_rows\tfinite_gene_correlations\tnegative_correlations\tpublished_rows\tmatched_published_rows\tmax_gene_r_error\tmax_median_error\n%d\t%d\t%d\t%d\t%d\t%d\t%.17g\t%.17g",
    length(shared),length(genes),sum(is.finite(rho)),sum(rho<0,na.rm=TRUE),nrow(pub),sum(!is.na(idx)),r_error,m_error),
    file.path(out,"independent-r.tsv"))
