# Rscript original_inputs.R spike|mouse NEW_DIR [RMSV000000292.1_SOURCE_DIR]
# Use the package's unchanged public spike standard or author-supplied mouse
# MaxQuant tables. Keep animal identities and replicate labels from the deposit.
args <- commandArgs(TRUE)
stopifnot(length(args) %in% 2:3, !file.exists(args[2L]))
suppressPackageStartupMessages(library(MSstats))
stopifnot(as.character(packageVersion("MSstats")) == "4.8.7",
          as.character(packageVersion("MSstatsConvert")) == "1.10.5")
dir.create(args[2L], recursive = TRUE)
out <- normalizePath(args[2L])
options(digits = 17)
write_input <- function(x, path) {
    x <- as.data.frame(x)
    num <- vapply(x, is.numeric, logical(1))
    x[num] <- lapply(x[num], function(z) ifelse(is.na(z), NA_character_, sprintf("%.17g", z)))
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
save_case <- function(id, x, w) {
    dir.create(file.path(out, id))
    saveRDS(x, file.path(out, id, "source-input.rds"))
    saveRDS(w, file.path(out, id, "source-contrasts.rds"))
    write_input(x, file.path(out, id, "features.tsv"))
    # Historical factor inputs require their declared level order; the mouse
    # inputs are character and test realignment with reversed table columns.
    supplied <- if (is.factor(x$Condition)) w else w[, rev(seq_len(ncol(w))), drop = FALSE]
    write_input(data.frame(Label = rownames(w), supplied, check.names = FALSE),
                file.path(out, id, "contrasts.tsv"))
}
if (args[1L] == "spike") {
    data(DDARawData, package = "MSstats")
    groups <- paste0("C", 1:6)
    pairs <- combn(groups, 2)
    w <- t(apply(pairs, 2, function(p) as.integer(groups == p[2]) - as.integer(groups == p[1])))
    dimnames(w) <- list(paste(pairs[2, ], pairs[1, ], sep = "-"), groups)
    save_case("spike", DDARawData, w)
} else if (args[1L] == "mouse") {
    source_dir <- normalizePath(args[3L])
    evidence <- as.data.frame(data.table::fread(file.path(source_dir, "quant/evidence.txt"), check.names = TRUE))
    groups <- as.data.frame(data.table::fread(file.path(source_dir, "quant/proteinGroups.txt"), check.names = TRUE))
    annotation <- read.csv(file.path(source_dir, "metadata/experimentalDesign_quant_annotation.csv"),
                           fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)
    stopifnot(nrow(annotation) == 24, length(unique(annotation$BioReplicate)) == 6,
              all(table(annotation$BioReplicate, annotation$Condition) == 2))
    x <- MSstats::MaxQtoMSstatsFormat(evidence, annotation, groups, useUniquePeptide = TRUE,
        summaryforMultipleRows = max, removeProtein_with1Peptide = TRUE,
        use_log_file = FALSE, verbose = FALSE)
    w <- matrix(c(-1, 1), 1L, dimnames = list("Liver-Cerebellum", c("Cerebellum", "Liver")))
    save_case("mouse-paired", x, w)
    # Prespecified disjoint subsets of the six real animals, using injection 1.
    subjects <- sort(unique(as.character(annotation$BioReplicate)))
    first_injection <- grepl("_rep1$", annotation$Run)
    keep <- with(annotation, (BioReplicate %in% subjects[1:3] & Condition == "Cerebellum") |
                             (BioReplicate %in% subjects[4:6] & Condition == "Liver"))
    runs <- annotation$Run[keep & first_injection]
    stopifnot(length(runs) == 6L, length(unique(annotation$BioReplicate[keep & first_injection])) == 6L)
    x <- as.data.frame(x)
    selected <- droplevels(x[as.character(x$Run) %in% runs, , drop = FALSE])
    stopifnot(length(unique(selected$Run)) == 6L)
    save_case("mouse-independent-control", selected, w)
} else stop("Choose spike or mouse.")
