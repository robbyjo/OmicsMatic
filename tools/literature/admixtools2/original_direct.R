# Direct scientific controls from the original GPL-3 release.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
method <- args[1]
input <- args[2]
output <- args[3]
suppressPackageStartupMessages(library(admixtools))
stopifnot(as.character(packageVersion("admixtools")) == "2.0.0")
future::plan(future::sequential)
if (!dir.create(output, recursive = TRUE)) stop("A new output directory is required")
file <- function(name) file.path(input, name)
out <- function(name) file.path(output, name)

if (method == "f2") {
  # Four population groups in the complete, previously released allmap genotype inputs.
  populations <- c("Basque", "French", "Han", "Yoruba")
  writeLines(populations, out("populations.txt"))
  set.seed(42L)
  result <- f2_from_geno(file("allmap"), pops = populations, blgsize = 0.05, maxmiss = 0,
                         maxmem = 800, auto_only = TRUE, remove_na = TRUE, verbose = FALSE)
  saveRDS(result, out("result.rds"))
  quit(status = 0)
}

if (method == "inputs") {
  # The authors' qpAdm/qpWave vignette and the graph-resampling example.
  left <- c("Altai_Neanderthal.DG", "Vindija.DG")
  right <- c("Chimp.REF", "Mbuti.DG", "Russia_Ust_Ishim.DG", "Switzerland_Bichon.SG")
  writeLines(left, out("left.txt"))
  writeLines(right, out("right.txt"))
  saveRDS(example_f2_blocks, out("blocks.rds"))
  saveRDS(as.matrix(example_graph[, c("from", "to")]), out("graph.rds"))
  for (i in c(1L, 100L)) {
    graph <- example_opt$graph[[i]]
    saveRDS(graph, out(paste0("graph-", i, ".rds")))
  }
  quit(status = 0)
}
blocks <- readRDS(file("blocks.rds"))
left <- readLines(file("left.txt"))
right <- readLines(file("right.txt"))
stored <- readRDS(file("graph.rds"))
seed <- 42L
set.seed(seed)
if (method == "qpadm") {
  result <- qpadm(blocks, left, right, target = "Denisova.DG", verbose = FALSE)
} else if (method == "qpwave") {
  result <- qpwave(blocks, left, right, verbose = FALSE)
} else if (method == "qpgraph") {
  result <- qpgraph(blocks, stored, seed = seed, numstart = 10L, return_fstats = TRUE,
                    verbose = FALSE)
} else if (method == "find-graphs") {
  # Both searches share one seeded R stream, as in a study's sequence of starts.
  result <- lapply(seq_len(2), function(i) {
    find_graphs(blocks, numadmix = 1L, outpop = "Chimp.REF", stop_gen = 3L,
                stop_gen2 = 3L, numgraphs = 3L, verbose = FALSE)
  })
} else if (method == "compare-graphs") {
  graphs <- list(readRDS(file("graph-1.rds")), readRDS(file("graph-100.rds")))
  fits <- qpgraph_resample_multi(blocks, graphs, nboot = 20L, numstart = 2L, verbose = FALSE)
  comparison <- compare_fits(fits[[1]]$score_test, fits[[2]]$score_test)
  result <- list(fits = fits, comparison = comparison)
} else {
  stop("Unknown original control")
}
saveRDS(result, out("result.rds"))
