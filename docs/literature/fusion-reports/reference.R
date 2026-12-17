# SPDX-License-Identifier: GPL-3.0-or-later
# Compare ranks and report membership using EnFusion 1.0.0 on anonymous labels.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
sources <- args[[1L]]
folder <- args[[2L]]
suppressPackageStartupMessages(library(dplyr))
source(file.path(sources, "utils_add_ranks.R"))
source(file.path(sources, "utils_results.R"))

callers <- c("Arriba" = "arriba", "CICERO" = "cicero", "FusionMap" = "fusionMap",
             "FusionCatcher" = "fusionCatcher", "JAFFA" = "jaffa",
             "MapSplice" = "mapSplice", "STAR-Fusion" = "starFusion")
source(file.path(sources, "utils_import.R"))
source(file.path(sources, "utils_equalize.R"))
options(readr.show_col_types = FALSE, readr.num_threads = 1)
originals <- c("Arriba" = "arriba", "CICERO" = "cicero", "FusionMap" = "fusion_map",
               "FusionCatcher" = "fusion_catcher", "JAFFA" = "jaffa",
               "MapSplice" = "map_splice", "STAR-Fusion" = "star_fusion")

# Run the unmodified import functions on sanitized report-shaped tables. The
# full equalizers also require private annotation paths. Take only the three
# original assignments that select labels and compute numerical support.
project <- function(caller, path) {
    source_name <- originals[[caller]]
    original <- get(paste0("equalize_", source_name))
    imported <- import_results(callers[[caller]], path)
    stopifnot(nrow(readr::problems(imported)) == 0L)
    env <- new.env(parent = environment(original))
    assign(source_name, imported, envir = env)
    targets <- c("Gene1", "Gene2", "SupportingReads")
    selected <- character()
    for (expr in as.list(body(original))[-1L]) {
        if (!is.call(expr) || !identical(expr[[1L]], as.name("<-"))) next
        lhs <- expr[[2L]]
        if (!is.call(lhs) || !identical(lhs[[1L]], as.name("$")) ||
            !identical(lhs[[2L]], as.name(source_name))) next
        target <- as.character(lhs[[3L]])
        if (target %in% targets) {
            eval(expr, env)
            selected <- c(selected, target)
        }
    }
    stopifnot(identical(selected, targets))
    data <- get(source_name, envir = env)
    data.frame(caller = caller, row = seq_len(nrow(data)), first = data$Gene1,
               second = data$Gene2, support = data$SupportingReads)
}
manifest <- read.delim(file.path(folder, "manifest.tsv"), quote = "", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(manifest$caller), all(manifest$caller %in% names(callers)))
obs <- do.call(rbind, lapply(seq_len(nrow(manifest)), function(i) {
    project(manifest$caller[i], file.path(folder, manifest$file[i]))
}))
stopifnot(all(obs$caller %in% names(callers)), nrow(obs) > 0L)
# The input holds only original row ordinals, anonymous labels and support.
# Fixed-width labels permit bytewise comparison under every locale.
stopifnot(all(grepl("^L[0-9]+$", c(obs$first, obs$second))))
all_data <- lapply(split(obs, obs$caller), function(x) {
    name <- unname(callers[[x$caller[1L]]])
    df <- tibble::tibble(
        RowID = x$row, Gene1 = x$first, Gene2 = x$second,
        HGNCSymbol1 = x$first, HGNCSymbol2 = x$second,
        UnorderedFusion = paste(pmin(x$first, x$second), pmax(x$first, x$second), sep = "+"),
        OrderedFusion = paste(x$first, x$second, sep = ">>"),
        SupportingReads = x$support, coverage = x$support)
    # Upstream selects these columns in its report. They have no role in
    # numerical rankings or overlap and remain empty throughout this audit.
    blanks <- c("multimatch1", "multimatch2", "alias_match_1", "alias_match_2",
                "Chr1", "Break1", "Strand1", "Chr2", "Break2", "Strand2",
                "FMFusionID", "FrameShiftClass", "FMKnownTranscript1",
                "FMKnownExonNumber1", "FMKnownExonNumber2", "FMKnownTranscript2",
                "FusionJunctionSequence")
    df[blanks] <- rep(list(rep("", nrow(df))), length(blanks))
    list(tool = name, df = add_ranks(name, df))
})
pairs <- lapply(all_data, function(x) unique(x$df$UnorderedFusion))
overlap <- get_overlapping_from_fusions(pairs)
# As in assemble_results.R, the upstream get_union_report() reads 'report'
# from its enclosing environment. Keep both original report calls in order.
report <- get_report(overlap, all_data)
combined <- order_union_report(get_union_report(get_union_from_fusions(pairs), all_data))
keys <- function(x) paste(x$Tool, x$Rank, sep = ":")
stopifnot(!anyDuplicated(keys(combined)),
          setequal(keys(report), keys(combined[combined$NumTools >= 2L, ])))
retained <- keys(combined)
ranks <- do.call(rbind, lapply(names(all_data), function(caller) {
    entry <- all_data[[caller]]
    data.frame(caller = caller, row = entry$df$RowID,
               rank = entry$df$Rank, total = entry$df$Total,
               retained = tolower(paste(entry$tool, entry$df$Rank, sep = ":") %in% retained))
}))
# The original ordering function drops AveRank after sorting.
combined <- combined %>% group_by(UnorderedFusion) %>% mutate(AveRank = mean(Rank)) %>% ungroup()
summary_rows <- combined[!duplicated(combined$UnorderedFusion), ]
partners <- strsplit(summary_rows$UnorderedFusion, "+", fixed = TRUE)
consensus <- data.frame(
    first = vapply(partners, "[[", character(1L), 1L),
    second = vapply(partners, "[[", character(1L), 2L),
    callers = summary_rows$NumTools, mean_rank = summary_rows$AveRank,
    overlap = tolower(summary_rows$UnorderedFusion %in% overlap),
    at_least_three = tolower(summary_rows$NumTools >= 3L))
write_reference <- function(data, name) {
    write.table(data, file.path(folder, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
write_reference(obs, "observations.tsv")
write_reference(ranks, "reference-ranks.tsv")
write_reference(consensus, "reference-consensus.tsv")
