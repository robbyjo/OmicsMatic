#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# P187 public liver data. Run in private scratch space with R_LIBS pointing
# to the Seurat 5.6.0 library. Only liver-summary.tsv contains aggregate data.
# Rscript --vanilla liver.R prepare study.rds table.tsv NEWDIR [ASSAY]
# Rscript --vanilla liver.R check DIR JAVA_OUTPUT

options(stringsAsFactors = FALSE, digits = 17)
types <- c("Hepatocytes", "LSEC", "Mesenchymal", "Kupffer", "NK-T", "Cholangiocytes", "B cells")
study.types <- setdiff(types, "B cells")

need <- function(ok, msg) {
    if (!isTRUE(ok)) stop(msg, call. = FALSE)
}

read.tsv <- function(path, fields, classes) {
    x <- read.delim(path, header = TRUE, check.names = FALSE, row.names = NULL,
                    stringsAsFactors = FALSE, colClasses = classes, quote = '"',
                    na.strings = character(), fill = FALSE, comment.char = "",
                    fileEncoding = "UTF-8")
    need(identical(names(x), fields) && !anyNA(x), "Unexpected TSV columns or missing values")
    x
}

write.tsv <- function(x, path) {
    need(!file.exists(path), "Refusing to replace a prior result")
    write.table(x, file = path, sep = "\t", quote = FALSE, row.names = FALSE,
                na = "NA", fileEncoding = "UTF-8")
}

valid.ids <- function(x) {
    length(x) > 0L && !anyNA(x) && !anyDuplicated(x) && all(nzchar(x)) &&
        !any(grepl("[\t\r\n]", x))
}

same.ids <- function(actual, expected, msg) {
    need(length(actual) == length(expected) && valid.ids(actual) && setequal(actual, expected), msg)
    match(actual, expected)
}

# Access stored attributes directly. In particular, do not instantiate or
# update the large chromatin, reduction or graph objects using Signac.
extract.study <- function(path, assay) {
    original <- readRDS(path)
    assays <- attr(original, "assays", exact = TRUE)
    message("Available assays: ", paste(names(assays), collapse = ", "))
    need(assay %in% names(assays), "Supply the exact count assay name. No automatic corrected-assay fallback.")
    a <- assays[[assay]]
    x <- attr(a, "counts", exact = TRUE)
    if (is.null(x)) x <- attr(a, "layers", exact = TRUE)[["counts"]]
    message("Selected count storage: ", class(x)[1], " dimensions ", paste(dim(x),collapse=" x "))
    need(inherits(x, "dgCMatrix"), "Expected a single sparse dgCMatrix counts slot or counts layer")
    # Assay5 can store dimnames on the feature and cell maps instead of the layer.
    axis.names <- function(slot, size) {
        map <- attr(a, slot, exact = TRUE)
        ids <- rownames(map)
        if (length(ids) != size && "counts" %in% colnames(map)) {
            ids <- ids[map[, "counts"]]
        }
        need(length(ids) == size, "Count axis cannot be matched to its assay map")
        ids
    }
    if (is.null(rownames(x))) rownames(x) <- axis.names("features", nrow(x))
    if (is.null(colnames(x))) colnames(x) <- axis.names("cells", ncol(x))
    need(valid.ids(rownames(x)) && valid.ids(colnames(x)), "Invalid count matrix identifiers")
    meta <- attr(original, "meta.data", exact = TRUE)
    fields <- c("celltype_dXRNA_res.0.25_harmony", "demuxlet_sample_id")
    need(is.data.frame(meta) && all(fields %in% names(meta)), "Missing required study metadata")
    idx <- same.ids(colnames(x), rownames(meta), "Assay and metadata cells differ")
    cells <- data.frame(cell = colnames(x), cell_type = as.character(meta[[fields[1]]][idx]),
                        donor = as.character(meta[[fields[2]]][idx]))
    list(counts = x, cells = cells)
}

validate.counts <- function(x) {
    methods::validObject(x)
    # Avoid materializing a second full-length vector of nonzero values.
    n <- length(x@x)
    need(n > 0L, "Empty counts layer")
    zeros <- FALSE
    fractional <- 0
    for (start in seq.int(1L, n, by = 1000000L)) {
        block <- x@x[start:min(n, start + 999999)]
        need(all(is.finite(block)) && all(block >= 0), "Expected nonnegative finite counts")
        fractional <- fractional + sum(block != trunc(block))
        zeros <- zeros || any(block == 0)
    }
    message("Noninteger stored values retained: ", fractional)
    list(x = if (zeros) Matrix::drop0(x) else x, fractional = fractional)
}

table.groups <- function(cells, path) {
    s1 <- read.tsv(path, c("donor", "cell_type", "cells"), "character")
    need(nrow(s1) == 280L && length(unique(s1$donor)) == 40L &&
         all(grepl("^[0-9]+$", s1$donor)) && all(s1$cell_type %in% types) &&
         !anyDuplicated(s1[c("donor", "cell_type")]), "Invalid Table S1 coverage")
    missing <- s1$cells == "NA"
    need(sum(missing) == 7L && length(unique(s1$donor[missing])) == 1L &&
         all(grepl("^[0-9]+$", s1$cells[!missing])), "Unexpected Table S1 missing counts")
    s1$cells <- as.integer(replace(s1$cells, missing, "0"))
    need(sum(s1$cells == 0 & !missing) == 1L && all(s1$cell_type[s1$cells == 0 & !missing] == "B cells"),
         "Unexpected Table S1 zero groups")
    s1$group <- paste(s1$cell_type, s1$donor, sep = "_")
    key <- paste(cells$cell_type, cells$donor, sep = "_")
    k <- match(key, s1$group)
    need(!anyNA(k) && !anyNA(cells) && all(cells$cell_type %in% types) &&
         all(grepl("^[0-9]+$", cells$donor)) && nrow(cells) == 68398L &&
         identical(tabulate(k, nbins = nrow(s1)), s1$cells),
         "Published and observed cell type by donor totals differ")
    s1[s1$cells > 0L, c("group", "cells", "cell_type", "donor")]
}

prepare <- function(path, table.path, dir, assay = "dXbg") {
    need(!file.exists(dir), "Choose a new private output directory")
    need(requireNamespace("Matrix", quietly = TRUE), "Matrix is required")
    need(as.character(packageVersion("Seurat")) == "5.6.0", "Seurat 5.6.0 required")
    extracted <- extract.study(path, assay)
    message("Count entries: ", length(extracted$counts@x), " features: ", nrow(extracted$counts))
    invisible(gc())
    cells <- extracted$cells
    validated <- validate.counts(extracted$counts)
    x <- validated$x
    rm(extracted)
    groups <- table.groups(cells, table.path)
    need(nrow(groups) == 272L, "Unexpected observed group count")
    message("Using counts from assay ", assay, ". The historical eQTL assay is unspecified.")
    genes <- rownames(x)
    need(dir.create(dir, mode = "0700"), "Cannot create private output directory")
    Matrix::writeMM(x, file.path(dir, "counts.mtx"))
    write.tsv(data.frame(gene = genes), file.path(dir, "genes.tsv"))
    write.tsv(cells, file.path(dir, "cells.tsv"))

    # Preserve exact input names even if some would be rewritten by Seurat.
    safe <- paste0("gene", seq_along(genes))
    rownames(x) <- safe
    md <- cells[c("cell_type", "donor")]
    rownames(md) <- cells$cell
    suppressPackageStartupMessages(library(Seurat))
    obj <- SeuratObject::CreateSeuratObject(counts = x, assay = "RNA", meta.data = md,
                                            min.cells = 0, min.features = 0, project = "P187")
    need(identical(rownames(obj), safe) && identical(colnames(obj), cells$cell),
         "Reconstructed Seurat axes differ")
    reference <- Seurat::AggregateExpression(obj, assays = "RNA", group.by = c("cell_type", "donor"),
                                              return.seurat = FALSE, verbose = FALSE)[["RNA"]]
    need(identical(rownames(reference), safe), "Reference genes differ")
    rownames(reference) <- genes
    idx <- same.ids(colnames(reference), groups$group, "Seurat groups differ from Table S1")
    groups <- groups[idx, , drop = FALSE]
    # Changing the reduction order can affect low bits of fractional counts.
    total <- Matrix::rowSums(x)
    need(all(abs(Matrix::rowSums(reference) - total) <= 1e-10 * pmax(1, abs(total))),
         "Reference counts were not conserved")
    saveRDS(list(counts = reference, groups = groups, source_assay = assay, fractional = validated$fractional,
                 seurat_version = as.character(packageVersion("Seurat"))),
            file.path(dir, "expected.rds"), compress = FALSE)
    message("Prepared ", length(genes), " genes, ", nrow(cells), " nuclei and ", nrow(groups), " observed groups.")
}

check.counts <- function(dir, ref, groups) {
    fields <- c("group", "cells", "cell_type", "donor")
    actual <- read.tsv(file.path(dir, "groups.tsv"), fields,
                       c("character", "integer", "character", "character"))
    i <- same.ids(actual$group, groups$group, "Java grouping labels differ")
    for (field in fields[-1]) {
        need(all(actual[[field]] == groups[[field]][i]), "Java group sizes or assignments differ")
    }
    path <- file.path(dir, "counts.tsv")
    header <- strsplit(readLines(path, n = 1L, encoding = "UTF-8"), "\t", fixed = TRUE)[[1]]
    need(header[1] == "gene", "Missing gene header")
    cols <- same.ids(header[-1], colnames(ref), "Java count columns differ")
    values <- read.tsv(path, header, c("character", rep("numeric", length(cols))))
    rows <- same.ids(values$gene, rownames(ref), "Java count genes differ")
    largest <- 0
    for (j in seq_along(cols)) {
        target <- ref[rows, cols[j]]
        actual <- values[[j + 1L]]
        difference <- abs(actual - target)
        need(all(difference <= 1e-12 * pmax(1, abs(target))) && all((actual >= 10) == (target >= 10)),
             "Java and Seurat counts or threshold classifications differ")
        largest <- max(largest, difference)
    }
    largest
}

check.filtered <- function(dir, ref, groups) {
    n <- nrow(ref)
    eligible <- vapply(study.types, function(type) {
        rowSums(ref[, groups$cell_type == type, drop = FALSE] >= 10)
    }, numeric(n))
    gate <- eligible >= 10
    decision <- read.tsv(file.path(dir, "eligibility.tsv"),
                         c("cell_type", "gene", "donors_ge10", "keep"),
                         c("character", "character", "integer", "character"))
    i <- match(decision$gene, rownames(ref))
    j <- match(decision$cell_type, study.types)
    key <- (j - 1L) * n + i
    need(!anyNA(key) && length(key) == length(gate) && !anyDuplicated(key),
         "Eligibility must contain every gene once per retained cell type")
    need(all(decision$donors_ge10 == eligible[key]) &&
         all(decision$keep == ifelse(gate[key], "true", "false")), "Gene eligibility differs")
    filtered <- read.tsv(file.path(dir, "filtered.tsv"), c("cell_type", "gene", "donor", "count"),
                         c("character", "character", "character", "numeric"))
    i <- match(filtered$gene, rownames(ref))
    j <- match(paste(filtered$cell_type, filtered$donor, sep = "_"), groups$group)
    k <- match(filtered$cell_type, study.types)
    need(!anyNA(i) && !anyNA(j) && !anyNA(k) && all(filtered$donor == groups$donor[j]) &&
         all(filtered$cell_type == groups$cell_type[j]), "Unknown or excluded filtered identity")
    key <- (j - 1L) * n + i
    n.expected <- sum(colSums(gate)[match(groups$cell_type, study.types, nomatch = 0L)])
    need(length(key) == n.expected && !anyDuplicated(key) && all(gate[(k - 1L) * n + i]),
         "Incorrect filtered membership, duplicate rows or missing zero counts")
    target <- ref[key]
    difference <- abs(filtered$count - target)
    need(all(difference <= 1e-12 * pmax(1, abs(target))) &&
         all((filtered$count >= 10) == (target >= 10)), "Filtered count differs from original Seurat")
    list(retained = colSums(gate), entries = length(key), error = max(0, difference))
}

check <- function(dir, java) {
    dest <- file.path(dir, "liver-summary.tsv")
    need(!file.exists(dest), "Refusing to replace an existing summary")
    need(requireNamespace("Matrix", quietly = TRUE), "Matrix is required")
    expected <- readRDS(file.path(dir, "expected.rds"))
    ref <- as.matrix(expected$counts)
    groups <- expected$groups
    need(expected$seurat_version == "5.6.0" && identical(colnames(ref), groups$group),
         "Expected a Seurat 5.6.0 reference with matched groups")
    full.error <- check.counts(java, ref, groups)
    filtered <- check.filtered(java, ref, groups)
    retained <- filtered$retained
    write.tsv(data.frame(assay = expected$source_assay, fractional = expected$fractional,
                         full = length(ref), full_max_abs_error = full.error,
                         filtered = filtered$entries, filtered_max_abs_error = filtered$error),
              file.path(dir, "liver-comparison.tsv"))
    result <- do.call(rbind, lapply(types, function(type) {
        indices <- which(groups$cell_type == type)
        data.frame(cell_type = type, donors = length(indices), cells = sum(groups$cells[indices]),
                   genes = nrow(ref), retained = unname(retained[type]),
                   profiles_below_ten_cells = sum(groups$cells[indices] < 10L),
                   counts_total = sum(ref[, indices, drop = FALSE]))
    }))
    write.tsv(result, dest)
    message("PASS. All observed group labels, sizes, counts, decisions and filtered rows matched.")
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) %in% 4:5 && args[1] == "prepare") {
    do.call(prepare, as.list(args[-1]))
} else if (length(args) == 3L && args[1] == "check") {
    check(args[2], args[3])
} else {
    stop("Use prepare study.rds table.tsv NEWDIR [ASSAY] or check DIR JAVA_OUTPUT", call. = FALSE)
}
