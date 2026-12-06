#!/usr/bin/env Rscript
# Reconstruct the five public non-targeting GSE299740 RNA samples from the authors' v1.1.1 settings.
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2)
stopifnot(as.character(packageVersion("Seurat")) == "5.2.1")
stage <- args[[1]]
root <- normalizePath(args[[2]], mustWork = TRUE)
samples <- c("29382_nt", "29385_nt", "29419_nt", "29533_nt", "29548_nt")
work <- file.path(root, "work")
out <- file.path(root, "results")
dir.create(work, showWarnings = FALSE)
dir.create(out, showWarnings = FALSE)
set.seed(775)
options(future.globals.maxSize = 1891289600)
future::plan("sequential")
save_json <- function(value, filename) {
  jsonlite::write_json(value, filename, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null")
}
warnings_seen <- character()
warnlog <- function(w) {
  msg <- conditionMessage(w)
  warnings_seen <<- c(warnings_seen, msg)
}
prepare <- function() {
  dge <- file.path(root, "work", "DGE_filtered")
  mat <- ReadParseBio(dge)
  meta <- read.csv(file.path(dge, "cell_metadata.csv"), row.names = 1)
  stopifnot(identical(colnames(mat), rownames(meta)), setequal(unique(meta$sample[grepl("_nt$",meta$sample)]), samples))
  nt <- meta$sample %in% samples
  controls_alone <- CreateSeuratObject(mat[, nt], min.features = 100, min.cells = 20,
                                       names.field = 0, meta.data = meta[nt,,drop = FALSE])
  control_genes <- rownames(controls_alone)
  rm(controls_alone)
  gc()
  seu <- CreateSeuratObject(mat, min.features = 100, min.cells = 20, names.field = 0, meta.data = meta)
  stopifnot(all(control_genes %in% rownames(seu)))
  global <- rownames(seu)
  raw_dim <- dim(mat)
  rm(mat)
  gc()
  seu[["orig.ident"]] <- gsub("[0-9]+_", "", seu$sample)
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^mt-")
  counts_after_create <- ncol(seu)
  nt_in <- table(factor(meta$sample[nt], levels = samples))
  nt_create <- table(factor(seu$sample[seu$sample %in% samples], levels = samples))
  # Same strict subset as the authors. Only the five control samples are saved or modelled.
  seu <- subset(seu, subset = nFeature_RNA > 300 & nFeature_RNA < 10000 &
                  nCount_RNA < 100000 & nCount_RNA > 500 & percent.mt < 1)
  total_after_qc <- ncol(seu)
  selected <- subset(seu, cells = Cells(seu)[seu$sample %in% samples])
  rm(seu)
  gc()
  parts <- SplitObject(selected, split.by = "sample")
  stopifnot(setequal(names(parts), samples))
  for (id in samples) saveRDS(parts[[id]], file.path(work,paste0(id,"-raw.rds")), compress = FALSE)
  writeLines(global,file.path(work,"global-features.txt"))
  save_json(list(input_dimensions_features_cells = as.integer(raw_dim), all_library_features_after_create = length(global),
                 all_library_cells_after_create = counts_after_create, all_library_cells_after_strict_qc = total_after_qc,
                 control_only_features_after_create = length(control_genes),
                 additional_genes_from_combined_input = length(setdiff(global,control_genes)),
                 control_cells = lapply(setNames(samples,samples), function(id)
                   list(input = unname(nt_in[id]), after_create = unname(nt_create[id]), after_strict_qc = ncol(parts[[id]]))),
                 warnings = as.list(unique(warnings_seen))), file.path(out,"preparation.json"))
}
fit <- function(id) {
  stopifnot(id %in% samples)
  x <- readRDS(file.path(work,paste0(id,"-raw.rds")))
  pre <- GetAssayData(x,assay = "RNA",layer = "counts")
  stopifnot(all(x$sample == id), all(x$percent.mt < 1), all(is.finite(x$percent.mt)))
  stopifnot(requireNamespace("glmGamPoi",quietly = TRUE))
  x <- SCTransform(object = x, method = "glmGamPoi", vars.to.regress = "percent.mt", variable.features.n = 3000)
  m <- GetAssayData(x, assay = "SCT", layer = "counts")
  stopifnot(identical(colnames(pre),colnames(m)), all(rownames(m) %in% rownames(pre)),
            all(is.finite(m@x)), all(m@x >= 0), all(m@x == round(m@x)))
  # Stash the sparse corrected counts for assembly, retaining coordinates and sample order.
  saveRDS(m,file.path(work,paste0(id,"-sct-counts.rds")),compress = FALSE)
  models <- x[["SCT"]]@SCTModel.list
  model_arguments <- lapply(models, function(model) {
    a <- model@arguments
    a[intersect(c("method","vst.flavor","min_cells","n_cells","n_genes","exclude_poisson","fix_slope","fix_intercept"), names(a))]
  })
  diff <- m - pre[rownames(m),colnames(m),drop = FALSE]
  save_json(list(sample = id, status = "completed", cells = ncol(m), corrected_features = nrow(m),
      corrected_nonzero = nnzero(m), differing_raw_and_corrected_entries_on_common_features = nnzero(diff),
      model_arguments = model_arguments, pct_mt_range = range(x$percent.mt), variable_features = length(VariableFeatures(x[["SCT"]])),
      warnings = as.list(unique(warnings_seen))),file.path(out,paste0(id,"-fit.json")))
}
combine <- function() {
  fit_paths <- file.path(out,paste0(samples,"-fit.json"))
  stopifnot(all(file.exists(fit_paths)))
  fits <- lapply(fit_paths,jsonlite::read_json,simplifyVector = TRUE)
  keep <- vapply(fits, function(x) identical(x$status,"completed"),logical(1))
  if (!any(keep)) stop("No sample has a completed SCT fit; see individual fit records.")
  mats <- lapply(samples[keep],function(id) readRDS(file.path(work,paste0(id,"-sct-counts.rds"))))
  # Match the actual Seurat count-merge method; residual features are a separate assay slot.
  merged <- if (length(mats) == 1L) mats[[1L]] else SeuratObject::RowMergeSparseMatrices(mats[[1L]],mats[-1L])
  for (m in mats) {
    block <- merged[rownames(m),colnames(m),drop = FALSE]
    stopifnot(identical(colnames(block),colnames(m)), nnzero(block-m) == 0L,
              sum(merged[,colnames(m)]) == sum(m))
  }
  stopifnot(!anyDuplicated(rownames(merged)), !anyDuplicated(colnames(merged)))
  writeLines(rownames(merged),file.path(work,"query-genes.txt"))
  writeLines(colnames(merged),file.path(work,"query-cells.txt"))
  writeBin(merged@i,file.path(work,"query-i.i32"),size = 4L,endian = "little")
  writeBin(merged@p,file.path(work,"query-p.i32"),size = 4L,endian = "little")
  writeBin(as.integer(merged@x),file.path(work,"query-x.i32"),size = 4L,endian = "little")
  global <- readLines(file.path(work,"global-features.txt"))
  save_json(list(samples_completed = as.list(samples[keep]), failures = as.list(samples[!keep]),
      cells = ncol(merged), combined_corrected_features = nrow(merged), corrected_nonzero = nnzero(merged),
      maximum_additional_global_genes_outside_control_sct_union = length(setdiff(global,rownames(merged))),
      all_saved_corrected_sample_count_blocks_exact_after_seurat_merge = TRUE),file.path(out,"combined.json"))
}
tryCatch(withCallingHandlers({
  if (stage == "prepare") prepare() else if(stage == "fit" && length(args) == 3) fit(args[[3]]) else
    if (stage == "combine") combine() else stop("Use prepare|fit|combine and provide the private run root.")
},warning = warnlog),error = function(e) {
  if(stage == "fit" && length(args) == 3 && args[[3]] %in% samples)
    save_json(list(sample = args[[3]], status = "failed", error = conditionMessage(e),
      warnings = as.list(unique(warnings_seen))),file.path(out,paste0(args[[3]],"-fit.json")))
  stop(e)
})
