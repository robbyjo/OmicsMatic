# Generate independent original-package controls on Linux (original controls used R 4.6.2).
# Rscript --vanilla reference.R NEWROOT /path/to/Ratio2/evidence.txt
options(stringsAsFactors = FALSE, warn = 1, error = function() {
    message("FAIL2. Check the R diagnostics, source versions and input checksums. Retry in a new directory.")
    quit(save = "no", status = 2L)
})
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
skip <- function(...) {
    message("SKIP3. ", ..., " Restore the prerequisite and retry in a new directory.")
    quit(save = "no", status = 3L)
}
pins <- c(artMS = "1.18.0", MSstats = "4.8.7", MSstatsConvert = "1.10.5")
for (pkg in c(names(pins), "yaml", "digest", "data.table")) {
    if (!requireNamespace(pkg, quietly = TRUE) ||
        (pkg %in% names(pins) && as.character(packageVersion(pkg)) != pins[[pkg]]))
        skip("Install ", pkg, if (pkg %in% names(pins)) paste0(" ", pins[[pkg]]), " with its dependencies.")
}
if (!file.exists(args[2])) skip("Missing PXD002370 Ratio2 evidence.txt.")
ups <- normalizePath(args[2], mustWork = TRUE)
stopifnot(digest::digest(file = ups, algo = "sha256") ==
          "96dc192f3da4be6ac4bc3edd505e8d00c3655294a78f643fdc660f826a25a56e")
stopifnot(dir.create(args[1], recursive = TRUE))
root <- normalizePath(args[1], mustWork = TRUE)
data.table::setDTthreads(2L)
for (name in paste0("artms_data_ph_", c("keys", "evidence", "contrast", "config")))
    utils::data(list = name, package = "artMS", envir = .GlobalEnv)
tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

run <- function(profile) {
    d <- file.path(root, profile)
    stopifnot(dir.create(d))
    old <- setwd(d)
    on.exit(setwd(old))
    stopifnot(dir.create("reference"))
    if (profile == "UPS") {
        stopifnot(file.copy(ups, "evidence.txt"))
        group <- rep(c("UPS5", "UPS10"), 3L)
        tsv(data.frame(RawFile = sprintf("QEx2_%06d", c(88, 89, 97, 98, 109, 110)),
                       IsotopeLabelType = "L", Condition = group,
                       BioReplicate = paste0(group, "-R", rep(1:3, each = 2L)), Run = 1:6), "keys.tsv")
        writeLines("UPS10-UPS5", "contrast.tsv")
    } else {
        tsv(artms_data_ph_evidence, "evidence.txt")
        tsv(artms_data_ph_keys, "keys.tsv")
        stopifnot(identical(as.character(artms_data_ph_contrast), "Cal33-HSC6"))
        writeLines("Cal33-HSC6", "contrast.tsv")
    }
    # artMS derives its intermediate filename from the .txt suffix.
    if (!file.link("evidence.txt", "evidence.tsv")) stopifnot(file.copy("evidence.txt", "evidence.tsv"))
    cfg <- artms_data_ph_config
    cfg$files$evidence <- file.path(d, "evidence.txt")
    cfg$files$keys <- file.path(d, "keys.tsv")
    cfg$files$contrasts <- file.path(d, "contrast.tsv")
    cfg$files$output <- file.path(d, "reference", "results.txt")
    cfg$data$filters$modifications <- if (profile == "PH") "PH" else "AB"
    cfg$data$sample_plots <- cfg$output_extras$enabled <- 0L
    yaml::write_yaml(cfg, "settings.yaml")
    fit <- artMS::artmsQuantification(yaml_config_file = "settings.yaml", data_object = FALSE,
        display_msstats = FALSE, printPDF = FALSE, printTables = TRUE, return_results_object = TRUE)
    stopifnot(nrow(fit$ComparisonResult) == (if (profile == "UPS") 2212L else 2L),
              file.rename("evidence-mss.txt", "source.tsv"))
    writeLines(capture.output(sessionInfo()), "session.txt")
}
for (profile in c("PH", "AB", "UPS")) run(profile)
