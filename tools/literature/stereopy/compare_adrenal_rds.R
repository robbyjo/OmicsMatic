# Compare the complete original and packaged RDS files with the published GEO H5AD.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Usage: Rscript compare_adrenal_rds.R SOURCE.h5ad DIRECT.rds PACKAGED.rds NEW.json")
if (file.exists(args[4])) stop("Use a new output path")
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
h <- function(key) rhdf5::h5read(args[1], key)
spots <- as.character(h("obs/_index"))
genes <- as.character(h("var/_index"))
ptr <- as.integer(h("X/indptr"))
indices <- as.integer(h("X/indices"))
values <- as.numeric(h("X/data"))
stopifnot(length(spots) == 147301L, length(genes) == 30048L, length(values) == 13344526L,
          all(values == round(values)), min(values) > 0, anyDuplicated(spots) == 0L, anyDuplicated(genes) == 0L)
source <- sparseMatrix(i = indices+1L, p = ptr, x = values, dims = c(length(genes), length(spots)))
pos <- t(h("obsm/spatial"))
meta <- list(nCount_Spatial = h("obs/nCount_Spatial"), nFeature_Spatial = h("obs/nFeature_Spatial"),
             percent.mito = h("obs/percent.mito"), x = h("obs/x"), y = h("obs/y"))
codes <- as.integer(h("obs/orig.ident/codes"))
meta$orig.ident <- h("obs/orig.ident/categories")[codes+1L]
same <- function(a,b) {
    if (is.matrix(a) || is.matrix(b)) {
        if (!identical(dim(a), dim(b))) return(FALSE)
    }
    identical(as.vector(a), as.vector(b)) ||
        isTRUE(all.equal(as.vector(a), as.vector(b), check.attributes = FALSE, tolerance = 0))
}
check <- function(path) {
    obj <- readRDS(path)
    counts <- GetAssayData(obj, assay = "Spatial", slot = "counts")
    observed <- obj@meta.data
    stopifnot(identical(colnames(counts), spots), identical(rownames(counts), genes),
              identical(rownames(observed), spots), identical(dim(counts), dim(source)),
              nnzero(counts) == length(values), nnzero(counts-source) == 0L,
              identical(rownames(Embeddings(obj, "spatial")), spots),
              same(Embeddings(obj, "spatial"), pos), same(observed$x, pos[,1]), same(observed$y, pos[,2]))
    for (key in names(meta)) {
        actual <- observed[[key]]
        if (is.factor(actual)) actual <- as.character(actual)
        if (!same(actual, meta[[key]])) stop("Source metadata differs: ",key)
    }
    list(counts = counts, data = GetAssayData(obj, assay = "Spatial", slot = "data"),
         metadata = observed, spatial = unname(Embeddings(obj, "spatial")), images = names(obj@images))
}
direct <- check(args[2])
packaged <- check(args[3])
stopifnot(identical(direct$counts, packaged$counts), identical(direct$data, packaged$data),
          identical(direct$metadata, packaged$metadata), same(direct$spatial, packaged$spatial),
          identical(direct$images, packaged$images))
report <- list(study = "GSE253852", accession = "GSM8874478", input = "deposited adjusted cell-bin H5AD",
               genes = length(genes), cells = length(spots), nonzero_counts = length(values),
               total_molecules = sum(values), count_mismatches = 0L, coordinates_compared = length(pos),
               deposited_metadata_fields_verified = names(meta), ordered_gene_and_cell_ids_equal = TRUE,
               original_and_packaged_assay_data_identical = TRUE, image_count = length(packaged$images),
               source_h5ad_sha256 = "6118897be92bc0078f7aa8f96bf087d6f4842595ae732040de4e980012e74c60",
               named_script_sha256 = "509cf94a0aca7065533476d4389410b97ca86788e50a144bfc823a71c9ac0565",
               r_version = as.character(getRversion()), package_versions = as.list(vapply(
                  c("Seurat","SeuratObject","SeuratDisk","rhdf5","Matrix"),
                  function(p) as.character(packageVersion(p)), character(1))))
jsonlite::write_json(report, args[4], pretty = TRUE, auto_unbox = TRUE, digits = NA)
