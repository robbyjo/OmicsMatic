# Direct ggplot2 build of the author figure layers, using compact published inputs.
# Rscript study_layers.R INPUT_DIRECTORY NEW_OUTPUT_DIRECTORY
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2, dir.create(args[2], recursive = FALSE))
root <- normalizePath(args[1])
out <- normalizePath(args[2])
suppressPackageStartupMessages(library(ggplot2))
options(digits = 17)
Sys.setlocale("LC_COLLATE", "C")
input <- function(fig) read.delim(file.path(root, paste0(fig, ".tsv")), check.names = FALSE)
save_table <- function(x, name) write.table(x, file.path(out, name), quote = FALSE,
                                             row.names = FALSE, sep = "\t", na = "NA")
layers <- function(name, plot, names) {
    built <- ggplot_build(plot)
    stopifnot(length(built$data) == length(names))
    for (i in seq_along(names)) {
        d <- built$data[[i]]
        keep <- intersect(c("PANEL","group","x","y","xmin","xmax","ymin","ymax","colour","fill","se"), colnames(d))
        save_table(d[keep], paste0(name, "-", names[i], ".tsv"))
    }
    # Render each measured plot on an actual device after extracting its source layer data.
    ggsave(file.path(out, paste0(name, ".pdf")), plot = plot, width = 6, height = 4)
}
d <- input("p064-2a")
d$gene <- factor(d$gene, levels = unique(d$gene))
d$class <- factor(d$class, levels = unique(d$class))
tile <- ggplot(d, aes(gene, class, fill = expression)) +
    geom_tile(colour = "white", size = 0.2) +
    scale_fill_gradient(low = "white", high = "#447241", na.value = "gray70")
layers("p064-2a", tile, "tile")

d <- input("p129-1b")
# The authors' source-workbook replot imports method.level as character.
quartiles <- ggplot(d, aes(median.recall, median.precision, colour = method.level)) +
    geom_point(size = 5, alpha = 0.6) +
    geom_errorbar(aes(ymin = precision.lower, ymax = precision.upper), width = 0.01) +
    geom_errorbarh(aes(xmin = recall.lower, xmax = recall.upper), height = 0.01) +
    xlim(0, 1) + ylim(0, 1)
layers("p129-1b", quartiles, c("point","vertical","horizontal"))

d <- input("p129-1c")
observed <- ggplot(d, aes(2 * junctions, loose)) +
    geom_point(alpha = 0.5, size = 1) +
    geom_smooth(method = "lm", formula = y ~ x) +
    geom_abline(slope = 1, intercept = 0) +
    scale_x_continuous(trans = "log1p") + scale_y_continuous(trans = "log1p")
layers("p129-1c", observed, c("point","smooth","identity"))
smoothed <- ggplot_build(observed)$data[[2]]
pred <- predict(lm(y ~ x, data = d), data.frame(x = smoothed$x), interval = "confidence")
smooth_error <- max(abs(pred - as.matrix(smoothed[c("y","ymin","ymax")])))
stopifnot(smooth_error < 1e-10)

d <- input("p129-2b")
lines <- ggplot(d, aes(x, y, colour = series)) +
    geom_line(position = "identity", stat = "identity", size = 0.8) +
    xlim(-25, 25) + ylim(0, 3)
layers("p129-2b", lines, "line")

d <- input("p129-2c")
lines <- ggplot(d, aes(x, y, colour = series)) +
    geom_line(size = 0.8) + facet_grid(rows = vars(facet))
layers("p129-2c", lines, "line")
save_table(data.frame(ggplot2 = as.character(packageVersion("ggplot2")),
                      R = as.character(getRversion()), smooth_rows = nrow(smoothed),
                      smooth_vs_lm_max_abs = smooth_error), "runtime.tsv")
