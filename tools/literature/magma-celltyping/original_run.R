# Replay the authors' public ieu-a-298 example with the original R package.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Use original_run.R INPUT_CTD INPUT_SPECIES NAME NEW_OUTPUT")
input <- normalizePath(args[1]); species <- args[2]; label <- args[3]
out <- args[4]
if (dir.exists(out) || !dir.create(out, recursive = TRUE)) stop("Use a new output directory")
out <- normalizePath(out)
stopifnot(packageVersion("MAGMA.Celltyping") == "2.0.15", packageVersion("EWCE") == "1.16.0")
if (grepl("\\.rda$", input)) {
    bag <- new.env()
    objects <- load(input, envir = bag)
    stopifnot(length(objects) == 1L)
    ctd <- bag[[objects[[1]]]]
} else ctd <- readRDS(input)
work <- file.path(out, "MAGMA_Files", "ieu-a-298.tsv.gz.35UP.10DOWN")
dir.create(work, recursive = TRUE)
for (suffix in c(".genes.raw", ".genes.out")) {
    src <- system.file("extdata", "MAGMA_Files", "ieu-a-298", paste0("ieu-a-298", suffix),
                       package = "MAGMA.Celltyping", mustWork = TRUE)
    stopifnot(file.copy(src, file.path(work, paste0(basename(work), suffix))))
}
stopifnot(MAGMA.Celltyping:::magma_check(version = "1.10", return_version = TRUE) == "1.10")
result <- MAGMA.Celltyping::celltype_associations_pipeline(
    ctd = ctd, ctd_name = label, ctd_species = species, magma_dirs = work,
    run_linear = TRUE, run_top10 = TRUE, run_conditional = FALSE,
    force_new = TRUE, save_dir = NULL, nThread = 1L, version = "1.10", verbose = TRUE
)[[1]]
for (mode in c("linear", "top10")) {
    run <- result[[if (mode == "linear") "ctAssocsLinear" else "ctAssocsTop"]]
    if (is.null(run)) stop("Original analysis failed for ", mode)
    for (lev in seq_along(ctd)) {
        entry <- run[[paste0("level", lev)]]
        stem <- file.path(out, paste0(mode, "-level", lev))
        stopifnot(nrow(entry$results) > 0L, all(is.finite(entry$results$P)),
                  file.copy(entry$geneCovarFile, paste0(stem, "-input.txt")),
                  file.copy(entry$results_path, paste0(stem, ".gsa.out")))
        write.table(entry$results, paste0(stem, "-results.tsv"),sep="\t", quote=FALSE,row.names=FALSE)
    }
}
# Store source-prepared deciles and quantiles for an independently started --prepared-ctd adapter.
prepared <- MAGMA.Celltyping::prepare_quantile_groups(ctd=ctd, input_species=species, output_species="human")
saveRDS(prepared, file.path(out, "prepared-ctd.rds"))
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
cat("ORIGINAL COMPLETED", label, length(ctd), "\n")
