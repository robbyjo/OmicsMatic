# Independent scientific reading of a public tutorial log and sampled Newick trees.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
library(ape)
options(digits = 17)
trace <- read.delim(args[1], comment.char = "#", check.names = FALSE)
tree <- read.nexus(args[2])
output <- args[3]
stopifnot(nrow(trace) == 5001L, length(tree) == 1001L,
          identical(trace$Sample, seq.int(0L, 1000000L, 200L)),
          identical(as.integer(sub("^STATE_", "", names(tree))), seq.int(0L, 1000000L, 1000L)))
subset_rows <- function(n) seq.int(1L + floor(n * 0.10), n)
age_col <- intersect(c("mrca.age(human-chimp)", "mrcatime(human-chimp)"), names(trace))
stopifnot(length(age_col) == 1L)
names(trace)[match(age_col, names(trace))] <- "human_pan_age"
retained <- subset_rows(nrow(trace))
variables <- setdiff(names(trace), "Sample")
summary <- do.call(rbind, lapply(variables, function(v) {
    x <- trace[[v]][retained]
    stopifnot(all(is.finite(x)))
    ess <- as.numeric(coda::effectiveSize(coda::mcmc(x)))
    data.frame(variable = v, mean = mean(x), sd = sd(x), p025 = unname(quantile(x, 0.025)),
               median = median(x), p975 = unname(quantile(x, 0.975)), effective_size = ess,
               mean_mcse = if (ess > 0) sd(x) / sqrt(ess) else NA_real_)
}))
write.table(summary, file.path(output, "posterior.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
taxa <- sort(tree[[1]]$tip.label)
retained_trees <- subset_rows(length(tree))
sets <- character()
root_error <- sister_error <- maximum_distance_range <- 0
nonroot_edges <- 0L
for (i in seq_along(tree)) {
    t <- tree[[i]]
    n <- Ntip(t)
    stopifnot(identical(sort(t$tip.label), taxa), is.rooted(t), is.binary(t),
              length(t$edge.length) == 2L * n - 2L,
              all(is.finite(t$edge.length)), all(t$edge.length >= 0))
    depth <- node.depth.edgelength(t)
    tips <- depth[seq_len(n)]
    height <- max(tips)
    maximum_distance_range <- max(maximum_distance_range, diff(range(tips)))
    root_error <- max(root_error, abs(height - trace$TreeHeight[1L + 5L * (i - 1L)]))
    lca <- getMRCA(t, match(c("Homo_sapiens", "Pan"), t$tip.label))
    sister_error <- max(sister_error, abs(height - depth[lca] - trace$human_pan_age[1L + 5L * (i - 1L)]))
    nonroot_edges <- nonroot_edges + length(t$edge.length)
    if (i %in% retained_trees) {
        groups <- prop.part(t, check.labels = TRUE)
        for (g in groups) if (length(g) < n) {
            sets <- c(sets, paste(sort(attr(groups, "labels")[g]), collapse = "|"))
        }
    }
}
counts <- table(sets)
clades <- data.frame(clade = names(counts), retained_trees = as.integer(counts),
                     probability = as.integer(counts) / length(retained_trees))
write.table(clades, file.path(output, "clades.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
checks <- data.frame(trees = length(tree), binary_edges = nonroot_edges,
                     retained_tree_rows = length(retained_trees), retained_trace_rows = length(retained),
                     max_tree_root_vs_trace = root_error, max_human_pan_mrca_vs_trace = sister_error,
                     maximum_root_to_tip_length_range = maximum_distance_range,
                     max_posterior_minus_prior_plus_likelihood = max(abs(trace$posterior - trace$prior - trace$likelihood)),
                     max_likelihood_minus_partitions = max(abs(trace$likelihood -
                         rowSums(trace[grep("^treeLikelihood\\.", names(trace))]))),
                     ape_version = as.character(packageVersion("ape")),
                     coda_version = as.character(packageVersion("coda")))
write.table(checks, file.path(output, "checks.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
