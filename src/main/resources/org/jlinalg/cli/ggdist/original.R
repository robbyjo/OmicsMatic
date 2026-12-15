# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla. All study values and CLI options arrive as data.
args <- commandArgs(trailingOnly = TRUE)
opts <- setNames(as.list(args[seq(2, length(args), 2)]), args[seq(1, length(args), 2)])
if (nzchar(opts$library)) .libPaths(c(opts$library, .libPaths()))
if (!requireNamespace("ggdist", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE) ||
    as.character(utils::packageVersion("ggdist")) != "3.3.3") {
  message("Install ggdist 3.3.3 with its dependencies and select its R library with --ggdist-lib")
  quit(status = 3L)
}
options(digits = 17)
write_table <- function(d, path) {
  utils::write.table(d, path, sep = "\t", dec = ".", row.names = FALSE, quote = FALSE, na = "NA")
}
read_data <- function() {
  con <- if (endsWith(tolower(opts$input), ".gz")) gzfile(opts$input, "rt") else file(opts$input, "rt")
  on.exit(close(con))
  sep <- if (grepl("[.]csv([.]gz)?$", opts$input, ignore.case = TRUE)) "," else "\t"
  read.table(con, header = TRUE, sep = sep, quote = "\"", comment.char = "", check.names = FALSE,
             stringsAsFactors = FALSE, colClasses = "character", na.strings = character(), fill = FALSE)
}
raw <- read_data()
if (anyDuplicated(names(raw)) || !(opts$value %in% names(raw)) ||
    (nzchar(opts$group) && !(opts$group %in% names(raw)))) stop("Invalid or duplicated input column")
provided <- trimws(raw[[opts$value]])
missing <- provided %in% c("", ".", "NA", "NaN")
values <- suppressWarnings(as.numeric(provided))
if (any(!missing & !is.finite(values))) stop("Nonfinite or invalid numeric input in the value column")
groups <- if (nzchar(opts$group)) raw[[opts$group]] else rep("all", length(values))
if (any(!nzchar(groups) | grepl("[\r\n\t]", groups))) stop("Empty or multiline group identifiers are unsupported")
if (nzchar(opts$lower)) values <- pmax(values, as.numeric(opts$lower))
if (nzchar(opts$upper)) values <- pmin(values, as.numeric(opts$upper))
valid <- !missing
if (nzchar(opts$axis_lower)) valid <- valid & (values >= as.numeric(opts$axis_lower))
if (nzchar(opts$axis_upper)) valid <- valid & (values <= as.numeric(opts$axis_upper))
if (opts$scale == "log10") valid <- valid & (values > 0)
discarded <- sum(!valid)
if (discarded) warning(sprintf("%d missing, out-of-limits or log-ineligible value(s) omitted", discarded))
if (!any(valid)) stop("No finite, scale-eligible measurements remain")
d <- data.frame(value = values[valid], key = factor(groups[valid], levels = unique(groups[valid])))
if (nzchar(opts$alpha)) {
  if (!(opts$alpha %in% names(raw))) stop("The --alpha column is absent")
  d$opacity <- suppressWarnings(as.numeric(raw[[opts$alpha]][valid]))
  if (any(!is.finite(d$opacity) | d$opacity < 0 | d$opacity > 1)) stop("Alpha values must be finite and between 0 and 1")
}
if (nzchar(opts$colour)) {
  if (!(opts$colour %in% names(raw))) stop("The --color column is absent")
  d$colour <- raw[[opts$colour]][valid]
  if (any(!grepl("^#[[:xdigit:]]{6}$", d$colour))) stop("Supply #RRGGBB colors in the --color column")
}
rm(raw, provided, missing, values, groups, valid)
widths <- as.numeric(strsplit(opts$widths, ",", fixed = TRUE)[[1L]])
horizontal <- opts$orientation == "horizontal"
# geom_dots resolves the physical swarm only on the target graphics device.
render_swarm <- function(d, opts, horizontal, omitted) {
  if (!requireNamespace("beeswarm", quietly = TRUE)) {
    message("Install beeswarm into the selected R library for geom_dots(layout = 'swarm')")
    quit(status = 3L)
  }
  mapping <- if (horizontal) ggplot2::aes(x = value, y = key, group = key) else ggplot2::aes(y = value, x = key, group = key)
  if (!is.null(d$opacity)) mapping$alpha <- ggplot2::aes(alpha = opacity)$alpha
  if (!is.null(d$colour)) mapping$colour <- ggplot2::aes(colour = colour)$colour
  p <- ggplot2::ggplot(d, mapping) +
    ggdist::geom_dots(layout = "swarm", side = opts$side, linewidth = 0, shape = 16, size = 1.5) +
    ggplot2::scale_alpha_identity() + ggplot2::scale_colour_identity() +
    ggplot2::theme_classic() + ggplot2::theme(legend.position = "none")
  # Scale limits discard points outside the requested display, as in the authors' second swarm.
  limits <- c(if (nzchar(opts$axis_lower)) as.numeric(opts$axis_lower) else NA_real_,
              if (nzchar(opts$axis_upper)) as.numeric(opts$axis_upper) else NA_real_)
  if (any(!is.na(limits)) || opts$scale == "log10") {
    scale <- if (horizontal) ggplot2::scale_x_continuous else ggplot2::scale_y_continuous
    p <- p + scale(transform = opts$scale, limits = limits)
  }
  b <- ggplot2::ggplot_build(p)
  orig <- b$data[[1L]]
  v <- if (horizontal) "x" else "y"
  k <- if (horizontal) "y" else "x"
  kept <- is.finite(orig[[v]])
  layer <- data.frame(group = levels(d$key)[as.integer(orig[[k]][kept])], position = orig[[v]][kept],
                      alpha = if (!is.null(orig$alpha)) orig$alpha[kept] else NA_real_,
                      colour = orig$colour[kept])
  if (!nrow(layer)) stop("No swarm observations within scale limits")
  params <- b$layout$panel_params[[1L]]
  vr <- if (horizontal) params$x.range else params$y.range
  grDevices::pdf("plot.pdf", width = as.numeric(opts$plot_width), height = as.numeric(opts$plot_height), useDingbats = FALSE)
  on.exit(grDevices::dev.off())
  grid::grid.newpage()
  grid::grid.draw(ggplot2::ggplot_gtable(b))
  grid::grid.force()
  grobs <- grid::grid.ls(print = FALSE)
  matches <- grep("^GRID[.]dots_grob[.]", grobs$name)
  if (length(matches) != 1L) stop("Could not identify the rendered ggdist swarm")
  swarm <- grid::grid.get(grobs$name[matches])
  points <- Filter(function(child) inherits(child, "points"), swarm$children)
  if (length(points) != length(swarm$datas)) stop("Inconsistent original swarm point sets")
  parts <- lapply(seq_along(points), function(i) {
    dot <- points[[i]]
    source <- swarm$datas[[i]]
    id <- unique(source$group)
    if (length(id) != 1L || length(dot$x) != nrow(source)) stop("Inconsistent swarm group associations")
    x <- as.numeric(dot$x)
    y <- as.numeric(dot$y)
    u <- if (horizontal) x else y
    data.frame(group = levels(d$key)[id], x_npc = x, y_npc = y, position = vr[1] + diff(vr) * u,
               baseline_npc = source[[k]][1L], shape = dot$pch,
               fontsize_pt = dot$gp$fontsize, colour = dot$gp$col)
  })
  positions <- do.call(rbind, parts)
  if (nrow(positions) != nrow(layer) || any(!is.finite(positions$x_npc) | !is.finite(positions$y_npc)))
    stop("Incomplete original swarm coordinates")
  panels <- grep("^panel[.][0-9]+-", grid::grid.ls(viewports = TRUE, grobs = FALSE, print = FALSE)$name, value = TRUE)
  if (length(panels) != 1L) stop("Could not locate the original panel viewport")
  grid::seekViewport(panels[[1L]])
  panel <- data.frame(width_in = grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE),
                      height_in = grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE),
                      xmin = params$x.range[1], xmax = params$x.range[2], ymin = params$y.range[1], ymax = params$y.range[2])
  # Re-evaluate the pinned drawing method's automatic width at this exact viewport.
  # This also works for glyphs whose printed font size reached the engine's 0.5 pt minimum.
  ratio <- grid::convertUnit(grid::unit(swarm$dotsize * swarm$stackratio, "native"), "native",
                             axisFrom = v, axisTo = k, typeFrom = "dimension", valueOnly = TRUE)
  choose_width <- getFromNamespace("find_dotplot_binwidth", "ggdist")
  binwidths <- vapply(swarm$datas, function(data) {
    extent <- max(data[[paste0(k, "max")]] - data[[paste0(k, "min")]])
    choose_width(data[[v]], extent, ratio, swarm$stackratio, layout = "swarm")
  }, numeric(1L))
  panel$binwidth_npc <- min(binwidths)
  panel$binwidth_scale <- panel$binwidth_npc * diff(vr)
  write_table(panel, "panel.tsv")
  write_table(positions, "dots.tsv")
  write_table(layer, "layer.tsv")
  write_table(data.frame(key = c("ggdist", "ggplot2", "R", "beeswarm", "groups", "observations", "omitted", "dot_rows", "layer_rows"),
                         value = c(as.character(utils::packageVersion("ggdist")), as.character(utils::packageVersion("ggplot2")),
                                   as.character(getRversion()), as.character(utils::packageVersion("beeswarm")),
                                   length(unique(layer$group)), nrow(positions), omitted + sum(!kept),
                                   nrow(positions), nrow(layer))), "runtime.tsv")
}

if (opts$stat == "swarm") {
  render_swarm(d, opts, horizontal, discarded)
  quit(save = "no", status = 0L)
}
mapping <- if (horizontal) ggplot2::aes(x = value, y = key) else ggplot2::aes(y = value, x = key)
plot <- ggplot2::ggplot(d, mapping)
params <- list(side = opts$side, .width = widths, shape = 16, point_size = 2, slab_linewidth = 0)
if (opts$stat == "histogram") {
  params$density <- "histogram"
  if (nzchar(opts$bin)) {
    params$breaks <- ggdist::breaks_fixed(width = as.numeric(opts$bin))
    params$align <- ggdist::align_boundary(at = 0)
  }
  layer <- do.call(ggdist::stat_slabinterval, params)
} else {
  layer <- do.call(ggdist::stat_eye, params)
}
plot <- plot + layer + ggplot2::theme_classic()
limits <- c(if (nzchar(opts$axis_lower)) as.numeric(opts$axis_lower) else NA_real_,
            if (nzchar(opts$axis_upper)) as.numeric(opts$axis_upper) else NA_real_)
if (any(!is.na(limits)) || opts$scale == "log10") {
  scale <- if (horizontal) ggplot2::scale_x_continuous else ggplot2::scale_y_continuous
  plot <- plot + scale(transform = opts$scale, limits = limits)
}
built <- ggplot2::ggplot_build(plot)
original <- built$data[[1L]]
value_axis <- if (horizontal) "x" else "y"
group_axis <- if (horizontal) "y" else "x"
if (is.null(original$datatype) || !all(c("slab", "interval") %in% original$datatype)) {
  stop("ggdist returned an incomplete empirical layer; check group sample sizes and scale")
}
group_key <- levels(d$key)[as.integer(original[[group_axis]])]
stats <- data.frame(group = group_key, datatype = original$datatype, position = original[[value_axis]],
                    pdf = original$pdf, cdf = original$cdf, thickness = as.numeric(original$thickness),
                    width = original$.width, lower = original[[paste0(value_axis, "min")]],
                    upper = original[[paste0(value_axis, "max")]], n = original$n)
if (anyNA(group_key)) stop("Could not identify the group of a built layer row")
summary <- stats[stats$datatype == "interval", c("group", "width", "position", "lower", "upper")]
names(summary)[3L] <- "median"
# Verify that the actual built layer includes all requested groups and widths.
# median_qi uses R type-7 quantiles on the positions after any scale transformation.
by_key <- split(d$value, d$key)
for (key in names(by_key)) {
  v <- by_key[[key]]
  if (opts$scale == "log10") v <- log10(v)
  expected <- ggdist::median_qi(v, .width = widths)
  got <- summary[summary$group == key, ]
  rows <- match(expected$.width, got$width)
  if (nrow(got) != length(widths) || anyNA(rows) ||
      !isTRUE(all.equal(unname(as.matrix(got[rows, c("median", "lower", "upper")])),
                        unname(as.matrix(expected[, c("y", "ymin", "ymax")])), tolerance = 1e-10))) {
    stop("The built interval is incomplete or inconsistent with median_qi")
  }
}
write_table(summary, "intervals.tsv")
write_table(stats, "layer.tsv")
write_table(data.frame(key = c("ggdist", "ggplot2", "R", "groups", "observations", "omitted", "interval_rows", "layer_rows"),
                       value = c(as.character(utils::packageVersion("ggdist")), as.character(utils::packageVersion("ggplot2")),
                                 as.character(getRversion()), length(by_key), nrow(d), discarded, nrow(summary), nrow(stats))),
            "runtime.tsv")
grDevices::pdf("plot.pdf", width = as.numeric(opts$plot_width), height = as.numeric(opts$plot_height), useDingbats = FALSE)
grid::grid.newpage()
grid::grid.draw(ggplot2::ggplot_gtable(built))
invisible(grDevices::dev.off())
