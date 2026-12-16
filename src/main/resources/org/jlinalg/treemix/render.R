# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
script <- args[1]
stem <- args[2]
panel <- args[3]
order_file <- args[4]
dest <- args[5]
if (!requireNamespace("RColorBrewer", quietly = TRUE)) {
    message("Install the R package RColorBrewer into the library used by this Rscript.")
    quit(status = 3L)
}
source(script)
options(digits = 17)

render <- function(name, draw) {
    grDevices::pdf(file.path(dest, paste0(name, ".pdf")), width = 11, height = 9,
                   useDingbats = FALSE)
    on.exit(grDevices::dev.off())
    draw()
}

draw_tree <- function() {
    graphics::par(mar = c(5, 2, 2, 10), xpd = NA)
    graph <- plot_tree(stem)
    saveRDS(graph, file.path(dest, "tree-plot-data.rds"))
    write.table(graph$d, file.path(dest, "vertices.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)
    write.table(graph$e, file.path(dest, "edges.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)
}

# The stock plot assigns column labels from the rows by position. Verify those
# identities first so mixed stems or a reordered matrix cannot silently mislabel a cell.
matrix_populations <- function(suffix) {
    conn <- gzfile(paste0(stem, suffix), open = "rt")
    on.exit(close(conn))
    x <- read.table(conn, header = TRUE, check.names = FALSE, comment.char = "",
                    quote = "", row.names = 1, colClasses = "character")
    ids <- names(x)
    if (length(ids) < 2L || anyDuplicated(ids) || !identical(rownames(x), ids)) {
        stop("Row and column population names must match in ", suffix)
    }
    ids
}

draw_residuals <- function() {
    ids <- matrix_populations(".cov.gz")
    for (suffix in c(".modelcov.gz", ".covse.gz")) {
        if (!setequal(matrix_populations(suffix), ids)) {
            stop("Population names differ from observed covariance in ", suffix)
        }
    }
    order_path <- order_file
    if (!nzchar(order_path)) {
        order_path <- file.path(dest, "population-order.txt")
        writeLines(ids, order_path)
    }
    order <- read.table(order_path, colClasses = "character", comment.char = "", quote = "")
    if (ncol(order) > 2L || anyDuplicated(order[[1]]) || !setequal(order[[1]], ids)) {
        stop("Population order must list every observed population exactly once, with an optional colour column")
    }
    graphics::par(mar = c(9, 10, 2, 2))
    residuals <- plot_resid(stem, order_path)
    saveRDS(residuals, file.path(dest, "residual-plot-data.rds"))
    table <- data.frame(population = order[[1]], residuals, check.names = FALSE)
    write.table(table, file.path(dest, "residuals.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)
}

withCallingHandlers({
    if (panel != "residuals") render("tree", draw_tree)
    if (panel != "tree") render("residuals", draw_residuals)
}, warning = function(w) {
    cat(conditionMessage(w), "\n", file = file.path(dest, "r-warnings.txt"), append = TRUE)
})
writeLines(c(R.version.string, paste("RColorBrewer", packageVersion("RColorBrewer"))),
           file.path(dest, "plot-runtime.txt"))
