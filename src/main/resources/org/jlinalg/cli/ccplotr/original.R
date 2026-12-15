# SPDX-License-Identifier: GPL-3.0-or-later
# Render with the installed release and observe its selected rows while the graphics device opens.
arg <- commandArgs(trailingOnly = TRUE)
opts <- setNames(as.list(arg[seq(2L, length(arg), 2L)]), arg[seq(1L, length(arg), 2L)])
if (nzchar(opts$library)) .libPaths(c(opts$library, .libPaths()))
if (!requireNamespace("CCPlotR", quietly = TRUE) || as.character(utils::packageVersion("CCPlotR")) != "0.99.3") {
  message("Install CCPlotR 0.99.3 and its R dependencies or select its library with --library")
  quit(status = 3L)
}
options(digits = 17)
read_table <- function(path, required) {
  con <- if (endsWith(tolower(path), ".gz")) gzfile(path, "rt") else file(path, "rt")
  on.exit(close(con))
  sep <- if (grepl("[.]csv([.]gz)?$", path, ignore.case = TRUE)) "," else "\t"
  d <- utils::read.table(con, header = TRUE, sep = sep, quote = "\"", comment.char = "", colClasses = "character",
                         check.names = FALSE, stringsAsFactors = FALSE, na.strings = character(), fill = FALSE)
  if (anyDuplicated(names(d)) || !all(required %in% names(d)) || !nrow(d))
    stop("Expected a nonempty input with unique columns including ", paste(required, collapse = ", "))
  d <- d[required]
  if (any(vapply(d, function(x) any(grepl("[\t\r\n]", x)), logical(1L)))) stop("Fields must fit on one output line")
  d
}
number <- function(x, name) {
  v <- suppressWarnings(as.numeric(x))
  if (any(!is.finite(v))) stop("Expected finite numbers in ", name)
  v
}
write_table <- function(x, path) utils::write.table(x, path, sep = "\t", dec = ".", row.names = FALSE, quote = FALSE, na = "NA")
interactions <- read_table(opts$interactions, c("source", "target", "ligand", "receptor", "score"))
interactions$score <- number(interactions$score, "score")
if (any(!nzchar(as.matrix(interactions[c("source", "target", "ligand", "receptor")])))) stop("A cell or gene label is empty")
args <- list(cc_df = interactions, option = opts$option, n_top_ints = as.integer(opts$top), palette = opts$palette,
             cex = as.numeric(opts$cex), show_legend = opts$legend == "true", scale = opts$scale == "true")
if (opts$option == "C") {
  expr <- read_table(opts$expression, c("cell_type", "gene", "mean_exp"))
  expr$mean_exp <- number(expr$mean_exp, "mean_exp")
  args$exp_df <- expr
}
if (nzchar(opts$colors)) {
  colors <- read_table(opts$colors, c("cell_type", "color"))
  if (anyDuplicated(colors$cell_type)) stop("Duplicate cell_type in --cell-colors")
  grDevices::col2rgb(colors$color)
  args$cell_cols <- setNames(colors$color, colors$cell_type)
}
# The package draws immediately and returns no result table for options B/C. The standard
# graphics hook reads the actual cc_circos frame without replacing or tracing package code.
snapshot <- new.env(parent = emptyenv())
capture <- function(...) {
  if (exists("selected", envir = snapshot, inherits = FALSE)) return(invisible())
  for (i in rev(seq_len(sys.nframe()))) {
    if (identical(sys.function(i), circlize::circos.initialize)) {
      init <- sys.frame(i)
      snapshot$layout <- as.data.frame(init$sector)
    }
    if (identical(sys.function(i), circlize::chordDiagramFromDataFrame)) {
      chord <- sys.frame(i)
      snapshot$chords <- chord$df[c("rn", "cn", "value1", "value2", "o1", "o2", "x1", "x2")]
    }
    if (!identical(sys.function(i), CCPlotR::cc_circos)) next
    frame <- sys.frame(i)
    if (!exists("input_df", envir = frame, inherits = FALSE)) next
    snapshot$selected <- as.data.frame(frame$input_df)
    snapshot$colors <- frame$cell_cols
    if (opts$option != "A") {
      snapshot$widths <- frame$arr_wd
      snapshot$segments <- frame$segments
      snapshot$groups <- frame$grp
    }
    if (opts$option == "C") {
      snapshot$expression <- frame$gene_df
      snapshot$fill <- frame$inner.cols
      snapshot$breaks <- frame$brks
    }
    break
  }
  invisible()
}
render <- function() {
  prior <- getHook("before.plot.new")
  setHook("before.plot.new", capture, action = "append")
  on.exit(setHook("before.plot.new", prior, action = "replace"))
  grDevices::pdf("plot.pdf", width = as.numeric(opts$width), height = as.numeric(opts$height), useDingbats = FALSE)
  on.exit(grDevices::dev.off(), add = TRUE)
  do.call(CCPlotR::cc_circos, args)
}
render()
if (!exists("selected", snapshot, inherits = FALSE) || !nrow(snapshot$selected)) stop("Original plot produced no readable selection")
selected <- snapshot$selected
if (opts$option == "A") {
  links <- data.frame(source = as.character(selected$source), target = as.character(selected$target), count = selected$n)
  if (sum(links$count) != nrow(interactions)) stop("Incomplete original directed interaction counts")
} else {
  links <- selected[c("source", "target", "ligand", "receptor", "score", "source_lig", "target_rec")]
  links$arrow_width <- snapshot$widths
  if (any(!is.finite(links$arrow_width))) warning("Original arrow width is undefined for invariant selected scores")
  sectors <- data.frame(sector = snapshot$segments, cell_type = unname(snapshot$groups),
                        cell_color = unname(snapshot$colors[as.character(snapshot$groups)]))
  if (opts$option == "C") {
    sectors$mean_exp <- snapshot$expression[sectors$sector, "mean_exp"]
    sectors$expression_color <- unname(snapshot$fill[sectors$sector])
    if (anyNA(sectors$mean_exp)) warning("One or more selected sectors have no matching expression row")
    write_table(data.frame(expression_break = snapshot$breaks), "expression-breaks.tsv")
  }
  write_table(sectors, "sectors.tsv")
}
if (is.null(snapshot$chords) || !nrow(snapshot$chords) || is.null(snapshot$layout) || !nrow(snapshot$layout))
  stop("The original circlize draw produced no identifiable chord or sector geometry")
layout <- snapshot$layout
sectors_drawn <- data.frame(sector = as.character(layout$factor), minimum = layout$min.data, maximum = layout$max.data,
                            start_degree = layout$start.degree, end_degree = layout$end.degree)
write_table(sectors_drawn, "sector-layout.tsv")
write_table(snapshot$chords, "chords.tsv")
write_table(links, "links.tsv")
write_table(data.frame(key = c("CCPlotR", "R", "circlize", "ComplexHeatmap", "dplyr", "option", "input_rows", "link_rows", "chord_rows", "drawn_sectors", "sector_rows"),
                       value = c(as.character(utils::packageVersion("CCPlotR")), as.character(getRversion()),
                                 as.character(utils::packageVersion("circlize")), as.character(utils::packageVersion("ComplexHeatmap")),
                                 as.character(utils::packageVersion("dplyr")), opts$option, nrow(interactions), nrow(links), nrow(snapshot$chords), nrow(sectors_drawn),
                                 if (opts$option == "A") 0 else nrow(sectors))), "runtime.tsv")
