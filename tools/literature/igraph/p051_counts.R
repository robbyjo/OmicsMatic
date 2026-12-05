# Read the deposited cell-by-gene CSR matrix as a gene-by-cell R sparse matrix.
# Rscript --vanilla p051_counts.R DEPOSIT.h5ad NEW.rds
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, file.exists(args[1L]), !file.exists(args[2L]))
read_h5 <- function(name) as.vector(rhdf5::h5read(args[1L], name))
att <- rhdf5::h5readAttributes(args[1L], "/X")
stopifnot(identical(att[["encoding-type"]], "csr_matrix"))
cells <- read_h5("/obs/_index")
genes <- read_h5("/var/_index")
stopifnot(!anyDuplicated(cells), !anyDuplicated(genes),
          identical(as.integer(att$shape), c(length(cells), length(genes))))
invisible(loadNamespace("Matrix"))
counts <- methods::new("dgCMatrix", i = as.integer(read_h5("/X/indices")),
                       p = as.integer(read_h5("/X/indptr")), x = as.double(read_h5("/X/data")),
                       Dim = c(length(genes), length(cells)), Dimnames = list(genes, cells))
labels <- read_h5("/obs/labels_joint_source/categories")
index <- read_h5("/obs/labels_joint_source/codes")
stopifnot(all(index %in% (seq_along(labels) - 1L)))
bins <- read_h5("/obs/bin_count")
stopifnot(length(bins) == length(cells), all(is.finite(bins)), all(bins > 0), all(is.finite(counts@x)), all(counts@x >= 0))
saveRDS(list(counts = counts, bins = bins, label = labels[index + 1L]), args[2L], compress = FALSE, version = 2)
