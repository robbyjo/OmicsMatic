args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: p032_original.R edges.tsv vertices.tsv-or-none output-directory")
suppressPackageStartupMessages(library(igraph))
read_table <- function(path) {
    read.delim(path, sep = "\t", quote = "", comment.char = "", check.names = FALSE,
               stringsAsFactors = FALSE, colClasses = "character", na.strings = "\\N",
               fileEncoding = "UTF-8")
}
write_table <- function(table, name) {
    write.table(table, file.path(args[3], name), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = TRUE, na = "\\N", fileEncoding = "UTF-8")
}
edges <- read_table(args[1])
vertices <- if (args[2] == "-") NULL else read_table(args[2])
g <- graph_from_data_frame(edges, directed = TRUE, vertices = vertices)
write_table(as_data_frame(g, what = "edges"), "edges.tsv")
write_table(as_data_frame(g, what = "vertices"), "vertices.tsv")
degrees <- data.frame(name = as_ids(V(g)), check.names = FALSE)
for (d in c("in", "out", "all")) degrees[[d]] <- as.integer(degree(g, mode = d, loops = TRUE))
write_table(degrees, "degree.tsv")
writeLines(as.character(packageVersion("igraph")), file.path(args[3], "original-version.txt"))
