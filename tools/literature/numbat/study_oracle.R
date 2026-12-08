# Execute four original Rmd expressions on the anonymous expansion of the 24
# published frequency rows. Cell identifiers cannot be recovered from this table.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
stage <- args[[1]]
source <- readLines(file.path(stage, "refs", "ClonalAnalysis.Rmd"))
expanded <- read.delim(file.path(stage, "private", "frequency-expanded.tsv"), check.names = FALSE)
groups <- read.delim(file.path(stage, "private", "certified.tsv"), check.names = FALSE)
blocks <- grep("^dat(_count)? <- data.frame\\(Aberrant = sapply", source)
stopifnot(length(blocks) == 4L)
outputs <- list()
for (scope in c("general", "focused")) {
  freq <- groups[groups$embedding == scope, ]
  obs <- expanded[expanded$embedding == scope, ]
  clone <- c(normal = "Normal", aberrant = "Aberrant", other = "Other")[obs$clone]
  labels <- factor(obs$cluster, levels = freq$cluster)
  Adult <- data.frame(CellTypes_num_new2_ordered = labels, Clones = clone, row.names = NULL)
  Adult.foc <- data.frame(Clusters = labels, Clusters2 = labels, Clones = clone, row.names = NULL)
  for (start in blocks[if (scope == "general") 1:2 else 3:4]) {
    end <- grep("^\\}\\)\\)", source)
    end <- min(end[end >= start])
    eval(parse(text = source[start:end]))
  }
  stopifnot(all(dat_count$Normal == freq$normal), all(dat_count$Aberrant == freq$aberrant))
  outputs[[scope]] <- data.frame(embedding = scope, cluster = freq$cluster,
     normal = dat_count$Normal, aberrant = dat_count$Aberrant,
     normal_fraction = dat$Normal, aberrant_fraction = dat$Aberrant)
}
write.table(do.call(rbind, outputs), file.path(stage, "private", "original-rmd.tsv"),
            row.names = FALSE, quote = FALSE, sep = "\t")
