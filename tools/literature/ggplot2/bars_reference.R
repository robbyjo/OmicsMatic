# SPDX-License-Identifier: GPL-3.0-or-later
# Direct comparison of ggplot2-built layer data before any device transforms.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
.libPaths(c(args[1], .libPaths()))
library(ggplot2)
stopifnot(as.character(packageVersion("ggplot2")) == args[2],
          normalizePath(find.package("ggplot2")) == normalizePath(file.path(args[1], "ggplot2")))
options(digits = 17)
input <- function(name) read.delim(file.path(args[3], paste0(name, ".tsv")), stringsAsFactors = FALSE)
emit <- function(t, name) {
    write.table(t, file.path(args[4], paste0(name, ".tsv")), quote = FALSE,
                row.names = FALSE, sep = "\t", eol = "\n", na = "NA")
}
coords <- c("PANEL", "group", "x", "xmin", "xmax", "y", "ymin", "ymax")
bins <- c("1", "2", "3", "4", ">=5")
fills <- setNames(c("lightblue","lightblue1","lightblue2","lightblue3","lightblue4"), bins)
hex <- function(colours) apply(col2rgb(colours), 2, function(rgb) sprintf("#%02X%02X%02X",rgb[1],rgb[2],rgb[3]))
for (source in c("figure", "workbook")) {
    d <- input(source)
    d$cell <- factor(d$cell, unique(d$cell))
    d$category <- factor(d$category, bins)
    pt <- aggregate(count ~ cell, d, sum)
    multiplier <- max(pt$count) * 1.10
    pt$normalized <- pt$count / multiplier
    for (method in c("rows","weighted","col")) {
        name <- paste(source, method, sep = "-")
        bar <- switch(method,
            rows = geom_bar(data = d[rep(seq_len(nrow(d)), d$count), ], aes(cell, fill = category), position = "fill"),
            weighted = geom_bar(data = d, aes(cell, weight = count, fill = category), position = "fill"),
            col = geom_col(data = d, aes(cell, count, fill = category), position = "fill"))
        plot <- ggplot() + bar + geom_point(data = pt, aes(cell, normalized), colour = "red2") +
            scale_y_continuous(sec.axis = sec_axis(~ . * multiplier, name = "Number of sGenes", breaks = seq(0,1500,300))) +
            scale_x_discrete(limits = levels(d$cell)) + scale_fill_manual(values = fills)
        layers <- ggplot_build(plot)$data
        rectangles <- layers[[1]]
        points <- layers[[2]]
        rectangles$fill_hex <- hex(rectangles$fill)
        points$colour_hex <- hex(points$colour)
        if (method == "rows") {
            emit(rectangles[c("x","group","count","y","ymin","ymax","xmin","xmax","fill_hex")],
                 paste0(source, "-layer-1"))
            emit(points[c("x","group","y","colour_hex")], paste0(source, "-layer-2"))
        }
        fields <- if (method == "col") coords else c(coords, "count","prop")
        emit(rectangles[c(fields,"fill_hex")], name)
        points$total <- pt$count
        points$multiplier <- multiplier
        emit(points[c("PANEL","group","x","y","total","multiplier","colour_hex")], paste0(name, "-points"))
    }
}
# Small controls isolate sign, release, width, ordering and grouping semantics.
d <- input("control")
d$x <- as.double(d$x)
q <- ggplot(d, aes(x, h, fill = g))
summarize_layer <- function(layer, name, counts = FALSE) {
    fields <- if (counts) c(coords, "count","prop") else coords
    emit(ggplot_build(layer)$data[[1]][fields], name)
}
summarize_layer(q + geom_col(), "signed")
summarize_layer(q + geom_col(position = position_fill(reverse = TRUE)), "reverse")
summarize_layer(q + geom_col(position = "identity"), "identity")
summarize_layer(q + geom_col(position = "dodge", width = 0.8), "dodge")
summarize_layer(q + geom_col() + facet_wrap(~ panel), "faceted")
summarize_layer(ggplot(d,aes(x,fill = g, weight = w)) + geom_bar(), "weighted", TRUE)
summarize_layer(ggplot(d,aes(x)) + geom_bar(position = "identity"), "count", TRUE)
z <- input("zero")
summarize_layer(ggplot(z,aes(k, h, fill = g)) + geom_col(position = "fill"), "zero")
writeLines(capture.output(sessionInfo()), file.path(args[4], "session.txt"))
