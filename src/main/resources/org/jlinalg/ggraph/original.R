# Render an ordered, directed graph with the original ggraph 2.1.0 layers.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Expected one JSON request")
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  message("Install jsonlite in the selected R environment before running ggraph.")
  quit(status = 3L)
}
request <- jsonlite::fromJSON(args[[1L]], simplifyVector = FALSE)
opt <- request$options
product <- request$products
stage <- request$stage
if (!is.null(opt[["r-library"]])) .libPaths(c(opt[["r-library"]], .libPaths()))
diagnostics <- character()
warn <- function(text) diagnostics <<- unique(c(diagnostics, text))
get_opt <- function(key, fallback) if (is.null(opt[[key]])) fallback else opt[[key]]
save_frame <- function(table, name) {
  utils::write.table(table, file.path(product, name), sep = "\t", quote = FALSE,
                     row.names = FALSE, col.names = TRUE, na = "NA")
}
read_frame <- function(file) {
  if (!file.exists(file)) stop("Missing input table ", file)
  stream <- file(file, "rb")
  on.exit(close(stream))
  magic <- readBin(stream, "raw", n = 2L)
  close(stream)
  stream <- if (identical(magic, as.raw(c(0x1f, 0x8b)))) gzfile(file, "rt") else file(file, "rt")
  table <- utils::read.delim(stream, sep = "\t", colClasses = "character", quote = "",
                             comment.char = "", na.strings = character(), check.names = FALSE,
                             row.names = NULL, fill = FALSE, blank.lines.skip = FALSE)
  if (anyDuplicated(names(table)) || any(!nzchar(names(table)))) stop("Repeated or empty table header")
  table
}
column <- function(table, field, numeric = FALSE) {
  if (!field %in% names(table)) stop("Required table column unavailable: ", field)
  values <- table[[field]]
  if (!numeric) return(values)
  number <- suppressWarnings(as.numeric(values))
  if (any(is.na(number) & !values %in% c("", "NA"))) stop("Nonnumeric value in ", field)
  number
}
dep <- function(name) {
  if (!requireNamespace(name, quietly = TRUE)) {
    writeLines(paste("Install", name, "in the selected R environment."),
               file.path(stage, "runtime-error.txt"))
    quit(status = 3L)
  }
  as.character(utils::packageVersion(name))
}
choose <- function(table, keys) {
  table[, intersect(keys, names(table)), drop = FALSE]
}
render <- function() {
  if (!identical(request$operation, "render-original")) stop("Expected render-original")
  options(digits = 17, warn = 1)
  pkgs <- c("ggraph", "igraph", "ggplot2", "ggforce", "tidygraph", "ggrepel",
            "graphlayouts", "scales", "farver", "jsonlite")
  versions <- vapply(pkgs, dep, character(1))
  if (versions[["ggraph"]] != "2.1.0") {
    writeLines("Select ggraph 2.1.0 with --rscript or --r-library.",
               file.path(stage, "runtime-error.txt"))
    quit(status = 3L)
  }
  # ggplot2 3.4 looks up ggraph's named guide_edge_colourbar on the R search path.
  # Both original figure scripts attach ggraph before drawing their layers.
  suppressPackageStartupMessages(library(ggraph))
  style <- match.arg(opt$style, c("arc", "link", "p032-fig3", "p032-fig4", "p100-fig4d"))
  basic <- style %in% c("arc", "link")
  link <- style == "p100-fig4d"
  fig3 <- style == "p032-fig3"
  layout <- match.arg(get_opt("layout", if (link || style == "link") "fr" else "linear"), c("linear", "fr", "manual"))
  if ((layout == "manual") != !is.null(opt$coordinates)) stop("Use --coordinates only with --layout manual")
  format <- match.arg(get_opt("format", "pdf"), c("pdf", "png", "svg"))
  if (format == "svg") versions[["svglite"]] <- dep("svglite")
  width <- as.numeric(get_opt("width", 10))
  height <- as.numeric(get_opt("height", 10))
  dpi <- as.numeric(get_opt("dpi", 150))
  seed <- as.integer(get_opt("seed", 1))
  if (any(!is.finite(c(width, height, dpi, seed))) || min(width,height,dpi) <= 0)
    stop("Provide positive figure dimensions and DPI, and an integer random seed")
  nodes <- read_frame(opt$nodes)
  edges <- read_frame(opt$edges)
  vertices <- data.frame(name = column(nodes, "name"), stringsAsFactors = FALSE)
  if (!nrow(vertices) || any(!nzchar(vertices$name)) || anyDuplicated(vertices$name))
    stop("Supply distinct, nonempty node names")
  from <- column(edges, "from")
  to <- column(edges, "to")
  if (any(!from %in% vertices$name) || any(!to %in% vertices$name))
    stop("An edge names a vertex absent from the node table")
  ee <- data.frame(from = from, to = to, stringsAsFactors = FALSE)
  # 'weight' is the published width aesthetic. igraph uses an actual 'weight'
  # attribute as a spring weight, which neither published plotting call supplies.
  if (!basic) {
    ee$mapped_width <- column(edges, get_opt("edge-width", "weight"), TRUE)
    if (any(!is.finite(ee$mapped_width))) {
      warn(sprintf("The input contains %d missing or infinite edge widths. Inspect the original edge-paths.tsv and device warnings for their rendering.",sum(!is.finite(ee$mapped_width))))
    }
    if (!link) ee$mapped_colour <- column(edges, get_opt("edge-colour", "colour_value"), TRUE)
    if (!fig3 && !link) ee$mapped_linetype <- column(edges, get_opt("edge-linetype", "linetype"))
  } else {
    unused <- intersect(names(opt), c("edge-width", "edge-colour", "edge-linetype", "node-size",
                                      "node-font", "node-label-size", "node-fill"))
    if (length(unused)) stop("The basic style uses the original layer defaults. Remove --", unused[1])
  }
  vertices$mapped_label <- column(nodes, get_opt("node-label", if (link) "label" else "name"))
  if (fig3 || link) vertices$mapped_fill <- column(nodes, get_opt("node-fill", "fill"))
  if (link) {
    vertices$mapped_size <- column(nodes, get_opt("node-size", "size"), TRUE)
    vertices$mapped_font <- column(nodes, get_opt("node-font", "font"), TRUE)
    vertices$mapped_label_size <- column(nodes, get_opt("node-label-size", "label_size"), TRUE)
  }
  if (layout == "manual") {
    xy <- read_frame(opt$coordinates)
    names_in <- column(xy, "name")
    if (anyDuplicated(names_in) || !setequal(names_in, vertices$name))
      stop("The coordinate table must cover each node name exactly once")
    idx <- match(vertices$name, names_in)
    vertices$manual_x <- column(xy, "x", TRUE)[idx]
    vertices$manual_y <- column(xy, "y", TRUE)[idx]
    if (any(!is.finite(c(vertices$manual_x, vertices$manual_y)))) stop("Coordinates must be finite")
  }
  graph <- igraph::graph_from_data_frame(ee, directed = TRUE, vertices = vertices)
  ng <- tidygraph::as_tbl_graph(graph)
  set.seed(seed)
  coords <- switch(layout, linear = ggraph::create_layout(ng, layout="linear", circular=FALSE),
                   fr = ggraph::create_layout(ng, layout="igraph", algorithm="fr"),
                   manual = ggraph::create_layout(ng, layout="manual", x=manual_x, y=manual_y))
  if (!setequal(coords$name, vertices$name) || any(!is.finite(c(coords$x,coords$y)))) stop("Invalid original graph layout")
  p <- ggraph::ggraph(ng, layout=coords)
  if (basic) {
    edge_layer <- if (style == "link") ggraph::geom_edge_link() else ggraph::geom_edge_arc()
    p <- p + edge_layer + ggraph::geom_node_point() +
      ggraph::geom_node_text(ggplot2::aes(label=mapped_label))
  } else if (link) {
    p <- p + ggraph::geom_edge_link(ggplot2::aes(edge_width=mapped_width), edge_colour="grey90") +
      ggraph::geom_node_point(ggplot2::aes(fill=I(mapped_fill),size=I(mapped_size)), shape=21, colour="black") +
      ggraph::theme_graph(foreground="white",fg_text_colour="white") +
      ggraph::geom_node_text(ggplot2::aes(label=mapped_label,size=mapped_label_size,fontface=I(mapped_font)),
                             repel=TRUE, family="Helvetica") + ggplot2::theme_void() +
      ggraph::scale_edge_width(range=c(0.2,1)) + ggplot2::scale_size(range=c(3,5)) +
      ggplot2::theme(legend.position="none")
  } else {
    edge_map <- if (fig3) ggplot2::aes(colour=mapped_colour, edge_width=mapped_width) else
      ggplot2::aes(colour=mapped_colour,linetype=mapped_linetype,edge_width=mapped_width)
    cap <- if (fig3) 6 else 5
    p <- p + ggraph::geom_edge_arc(edge_map,
      arrow=grid::arrow(angle=30, length=grid::unit(if(fig3) 3 else 4, "mm"), type="open"),
      start_cap=ggraph::circle(cap,"mm"),end_cap=ggraph::circle(cap,"mm")) +
      ggraph::scale_edge_color_gradient2(mid="white",high="#994455",low="#004488",midpoint=0,
        na.value="white",limits=if(fig3) c(-3,1.5) else c(-2.5,2.25))
    if (fig3) {
      p <- p + ggraph::geom_node_point(shape=21,size=11,ggplot2::aes(fill=mapped_fill),
                                       alpha=.6,stroke=1,colour="grey70") +
               ggplot2::scale_fill_manual(name="regulation_direction",
                 values=c("Rest maintenance factor"="#DDDDDD","Activation promoter"="white",
                          "Not Perturbed"="white","NS"="grey70"))
    } else {
      p <- p + ggraph::geom_node_point(shape=21,size=11,fill="#DDDDDD",colour="grey70")
    }
    p <- p + ggraph::scale_edge_width(range=if(fig3) c(.5,1.5) else c(.7,1.7)) +
      ggraph::geom_node_text(ggplot2::aes(label=mapped_label),nudge_y=0,size=3) +
      ggplot2::labs(edge_colour="log2FoldChange",edge_width=if(fig3) "padj" else "-log10(padj)",
                    edge_linetype="assay") + ggraph::theme_graph(base_family="sans",base_size=11)
  }
  if (!is.null(opt$title)) p <- p + ggplot2::labs(title=opt$title)
  built <- ggplot2::ggplot_build(p)
  if (length(built$data) != 3L) stop("Expected three original plotting layers")
  save_frame(data.frame(name=coords$name,x=coords$x,y=coords$y,circular=coords$circular), "layout.tsv")
  geom <- built$data[[1]]
  geom_keys <- c("group","index","x","y","edge_width","edge_colour","edge_linetype","edge_alpha")
  if (!nrow(geom)) geom <- data.frame(group=integer(),index=numeric(),x=numeric(),y=numeric())
  original_edges <- ggraph::get_edges("short")(coords)
  source_row <- match(as.character(geom$group),as.character(original_edges$edge.id))
  if (anyNA(source_row)) stop("Cannot match an original geometry group to its directed edge")
  ids <- data.frame(edge_id=original_edges$edge.id[source_row],
                    from=coords$name[original_edges$from[source_row]],
                    to=coords$name[original_edges$to[source_row]])
  save_frame(cbind(ids,choose(geom, geom_keys)),"edge-paths.tsv")
  np <- built$data[[2]]
  nt <- built$data[[3]]
  if (nrow(np) != nrow(coords) || nrow(nt) != nrow(coords)) stop("Incomplete source node layers")
  save_frame(cbind(name=coords$name, choose(np,c("x","y","fill","colour","size","shape","alpha","stroke"))),"node-points.tsv")
  save_frame(cbind(name=coords$name, choose(nt,c("x","y","label","size","fontface","family","angle","alpha"))),"node-labels.tsv")
  plotfile <- file.path(product,paste0("graph.",format))
  ggplot2::ggsave(plotfile,p,width=width,height=height,units="in",dpi=dpi)
  if (!file.exists(plotfile) || file.info(plotfile)$size <= 0) stop("Original graphics device returned no figure")
  if (link || layout=="fr") warn(paste("Seed",seed,"sets the random state used by the selected layout and text layers. Compare historical coordinates only with corresponding original layout state."))
  n_groups <- length(unique(geom$group))
  if (n_groups < nrow(ee)) warn(sprintf("Original edge geometry retained %d of %d edge rows. Self or coincident endpoints can have no rendered path.",n_groups,nrow(ee)))
  list(operation=request$operation,style=style,layout=layout,seed=seed,format=format,
       vertices=nrow(nodes),edges=nrow(edges),edge_groups=n_groups,edge_path_points=nrow(geom),
       node_points=nrow(np),label_anchors=nrow(nt),figure_bytes=unname(file.info(plotfile)$size),
       r_version=as.character(getRversion()),packages=as.list(versions),warnings=as.list(diagnostics))
}
result <- tryCatch(withCallingHandlers(render(),warning=function(w) {
  warn(conditionMessage(w))
  invokeRestart("muffleWarning")
}),error=function(e) {
  writeLines(conditionMessage(e),file.path(stage,"runtime-error.txt"))
  message(conditionMessage(e))
  quit(status=2L)
})
jsonlite::write_json(result,file.path(stage,"original-result.json"),auto_unbox=TRUE,pretty=TRUE)
