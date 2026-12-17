# SPDX-License-Identifier: GPL-3.0-or-later
# verify.py extracts the SHA-256-pinned Bioconductor method into a new directory.
options(digits = 17, scipen = 999, warn = 2)
Sys.setlocale("LC_COLLATE", "C")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
src <- parse("pseudo_samples-methods.R")
stopifnot(identical(src[[1]][[2]], "pseudo_samples"))
pseudo_samples <- eval(src[[1]][[4]])  # unmodified matrix, data.frame method
eval(src[[length(src)]])               # original pseudo_sample_list
writeLines(c(R.version.string, paste("Matrix", packageVersion("Matrix"))), "runtime.txt")
save_tsv <- function(x, path, na = "NA") {
  write.table(x, path, row.names = FALSE, quote = FALSE, sep = "\t", na = na)
}
make_case <- function(label, sizes, min.cells, max.cells, seed, fun, scale, with.na = FALSE) {
  dir.create(label)
  file <- function(x) file.path(label, paste0(x, ".tsv"))
  group <- rep(seq_along(sizes), sizes)
  ids <- paste0("cell", seq_along(group))
  by <- data.frame(patient = c("P2", "P3", "P1", "P1", "P4", "P2")[group],
                   cell_type = c("T", "B", "T", "B", "T", "B")[group],
                   stringsAsFactors = FALSE)
  d <- matrix(as.numeric(seq_len(length(group)*11)^2 %% 23), nrow = 11,
              dimnames = list(paste0("gene", 1:11), ids))
  if (with.na) {
    d[1, ] <- NA
    d[4, seq(1, length(ids), 3)] <- NA
  }
  save_tsv(data.frame(cell = ids, by), file("cells"))
  save_tsv(data.frame(gene = rownames(d), d), file("counts"))
  set.seed(seed)
  sets <- pseudo_sample_list(d, by, min.cells, max.cells)
  set.seed(seed)
  result <- pseudo_samples(d, by, fun, scale, min.cells, max.cells)
  save_tsv(data.frame(gene = rownames(d), result, check.names = FALSE), file("reference"), na = "NaN")
  members <- list()
  for (key in names(sets)) {
    for (n in names(sets[[key]])) {
      cells <- sets[[key]][[n]]
      members[[length(members)+1]] <- data.frame(cell = cells, pseudobulk = paste(key, n, sep = "_"),
                                               position = seq_along(cells))
    }
  }
  save_tsv(do.call(rbind, members), file("members"))
}
small <- c(50, 51, 52, 200, 167, 85)
make_case("paper_cutoff", small, 51, Inf, 42, "sum", NULL)
make_case("seeded", c(2456, 50, 870, 200, 167, 85), 51, 100, 42, "sum", NULL)
make_case("fixed", small, 51, 51, 813, "mean", 100)
make_case("na_mean", small, 51, Inf, 42, "mean", 2.5, TRUE)
make_case("na_sum", small, 51, Inf, 42, "sum", NULL, TRUE)
