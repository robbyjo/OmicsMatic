# Draw one local phylogeny with the original Bioconductor ggtree 3.2.1.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Supply the local request JSON")
if (!requireNamespace("jsonlite", quietly=TRUE)) {
    message("Install jsonlite and the qualified ggtree 3.2.1 R library; see ORIGINAL.md")
    quit(status=3)
}
job <- jsonlite::read_json(args[[1]], simplifyVector=TRUE)
o <- job$options
dest <- job$products
fail <- function(reason, status=2L) {
    writeLines(as.character(reason), file.path(job$stage, "runtime-error.txt"))
    quit(status=status)
}
pkgs <- c("ggtree","ape","ggplot2","treeio","tidytree","jsonlite")
value <- function(key, default) if (is.null(o[[key]])) default else o[[key]]
flag <- function(key, default) value(key, if (default) "true" else "false") == "true"
format <- value("format", "pdf")
if (format == "svg") pkgs <- c(pkgs, "svglite")
for (p in pkgs) if (!requireNamespace(p, quietly=TRUE))
    fail(paste("Restore missing R package", p, "using the pinned runtime in ORIGINAL.md"), 3)
versions <- vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1))
if (versions[["ggtree"]] != "3.2.1") fail(paste("Expected ggtree 3.2.1; found", versions[["ggtree"]],
    "Select the verified Rscript or --r-library; see ORIGINAL.md"), 3)
warnings <- character()
notice <- function(msg) warnings <<- unique(c(warnings, msg))
options(digits=17)
suppressPackageStartupMessages(library(ggtree))
suppressPackageStartupMessages(library(ggplot2))

tab <- function(file) {
    header <- names(read.delim(file, nrows=0, check.names=FALSE, quote="", comment.char=""))
    if (length(header) < 2 || any(!nzchar(header)) || anyDuplicated(header))
        stop("Annotation TSV needs a key and distinct named data columns: ", basename(file))
    d <- read.delim(file, check.names=FALSE, quote="", comment.char="", stringsAsFactors=FALSE,
                    colClasses=c("character", rep(NA_character_, length(header)-1L)))
    if (!nrow(d) || anyNA(d[[1]]) || any(!nzchar(d[[1]])) || anyDuplicated(d[[1]]))
        stop("Missing or duplicate row keys in ", basename(file))
    d
}
save_table <- function(data, name) {
    data <- as.data.frame(data)
    for (key in names(data)) {
        if (is.list(data[[key]]))
            data[[key]] <- vapply(data[[key]], function(v)
                as.character(jsonlite::toJSON(v, auto_unbox=TRUE, digits=NA, na="null")), character(1))
        if (is.character(data[[key]]) && any(grepl("[\t\r\n]",data[[key]]),na.rm=TRUE))
            stop("Cannot write embedded tab or newline in ", key)
    }
    write.table(data, file.path(dest,name), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
}
read_one <- function() {
    file <- o$tree
    if (grepl("\\.gz$",file,ignore.case=TRUE)) {
        expanded <- file.path(job$scratch,"input.tree")
        con <- gzfile(file,"rb")
        out <- file(expanded,"wb")
        tryCatch(repeat { block <- readBin(con,raw(),1048576); if(!length(block)) break; writeBin(block,out) },
                 finally={close(con);close(out)})
        file <- expanded
    }
    fmt <- value("tree-format","auto")
    if (fmt == "auto") {
        start <- readLines(file, n=100L, warn=FALSE)
        fmt <- if (any(grepl("^\\s*#NEXUS", start,ignore.case=TRUE))) "nexus" else "newick"
    }
    if (fmt == "nexus" && any(grepl("\\[&[[:alnum:]_.%]+=",readLines(file,warn=FALSE))))
        notice("ape::read.nexus reads topology and edge lengths. Select --tree-format beast to import annotated BEAST node fields.")
    tree <- switch(fmt, newick=ape::read.tree(file), nexus=ape::read.nexus(file),
                   beast=treeio::read.beast(file), stop("Unsupported tree format"))
    if (inherits(tree,"multiPhylo") || inherits(tree,"treedataList"))
        stop("Select a single phylogeny for rendering. Multiple input trees were found.")
    phy <- if (inherits(tree,"treedata")) ape::as.phylo(tree) else tree
    if (!inherits(phy,"phylo") || length(phy$tip.label)<2L || anyNA(phy$tip.label) ||
        any(!nzchar(phy$tip.label)) || anyDuplicated(phy$tip.label))
        stop("Supply one tree with at least two distinct named tips.")
    if (!is.null(phy$edge.length) && any(!is.finite(phy$edge.length)))
        stop("The input tree contains nonfinite branch lengths")
    list(tree=tree, format=fmt, phy=phy)
}
render <- function() {
    parsed <- read_one()
    layout <- value("layout","rectangular")
    plot <- ggtree(parsed$tree, layout=layout, ladderize=flag("ladderize",TRUE),
                   right=flag("right",FALSE), branch.length=value("branch-length","branch.length"),
                   root.position=as.numeric(value("root-position",0)), open.angle=as.numeric(value("open-angle",0)))
    if (!is.null(o$metadata)) {
        md <- tab(o$metadata)
        if (names(md)[1]=="node") {
            if (any(!grepl("^[0-9]+$",md[[1]]))) stop("Node keys must be integer node IDs")
            md$node <- as.integer(md$node)
            if (anyNA(md$node) || anyDuplicated(md$node)) stop("Invalid or duplicate numeric node IDs")
            avail <- plot$data$node
        } else {
            if ("node" %in% names(md)) stop("Put the node key in the first column to use node IDs")
            names(md)[1] <- "label"
            avail <- plot$data$label[!is.na(plot$data$label)]
        }
        collide <- intersect(names(md)[-1], names(plot$data))
        if (length(collide)) stop("Metadata name already in tree: ", paste(collide,collapse=", "))
        matched <- md[[1]] %in% avail
        if (!any(matched)) stop("No metadata keys matched the tree")
        if (any(!matched)) notice(paste(sum(!matched),"metadata row(s) did not match a tree node or label."))
        plot <- plot %<+% md
    }
    colour <- o[["tip-colour"]]
    label <- value("tip-label","label")
    if (!is.null(colour)) {
        if (!colour %in% names(plot$data)) stop("Unknown --tip-colour column: ", colour)
        plot <- plot + geom_tippoint(aes(colour=.data[[colour]]))
    }
    if (flag("tip-labels",!is.null(o[["tip-label"]]))) {
        if (!label %in% names(plot$data)) stop("Unknown --tip-label column: ", label)
        if (is.null(colour)) plot <- plot + geom_tiplab(aes(label=.data[[label]]))
        else plot <- plot + geom_tiplab(aes(label=.data[[label]], colour=.data[[colour]]))
    }
    if (!is.null(o$heatmap)) {
        h <- tab(o$heatmap)
        rownames(h) <- h[[1]]
        h[[1]] <- NULL
        matches <- rownames(h) %in% parsed$phy$tip.label
        if (!any(matches)) stop("No heatmap row key matches a tree tip")
        if (any(!matches)) notice(paste(sum(!matches),"heatmap row(s) did not match a tip."))
        if (any(!parsed$phy$tip.label %in% rownames(h)))
            notice("Some tips have no heatmap row. The original gheatmap draws missing tiles for them.")
        plot <- gheatmap(plot, h, offset=as.numeric(value("offset",0)), width=as.numeric(value("width",1)))
    }
    built <- ggplot_build(plot)
    save_table(plot$data, "nodes.tsv")
    layers <- lapply(seq_along(built$data), function(i) {
        d <- as.data.frame(built$data[[i]])
        d$layer <- rep(i,nrow(d)); d$geom <- rep(class(plot$layers[[i]]$geom)[1],nrow(d))
        d
    })
    save_table(dplyr::bind_rows(layers),"tree-layers.tsv")
    if (!is.null(o$heatmap)) {
        ix <- which(vapply(plot$layers, function(x) inherits(x$geom,"GeomTile"), logical(1)))
        if(length(ix)!=1L) stop("Cannot identify the original heatmap layer")
        save_table(plot$layers[[ix]]$data,"heatmap.tsv")
    }
    outfile <- file.path(dest,paste0("tree.",format))
    w <- as.numeric(value("figure-width",10)); h <- as.numeric(value("figure-height",8))
    dpi <- as.integer(value("dpi",150))
    switch(format, pdf=grDevices::pdf(outfile,width=w,height=h,useDingbats=FALSE),
        png=grDevices::png(outfile,width=w,height=h,units="in",res=dpi,type="cairo"),
        svg=svglite::svglite(outfile,width=w,height=h))
    tryCatch(print(plot),finally=grDevices::dev.off())
    list(operation=job$operation, packages=as.list(versions), R=as.character(getRversion()),
         tree_format=parsed$format, layout=layout, tips=length(parsed$phy$tip.label),
         nodes=nrow(plot$data), layers=length(layers), figure_bytes=unname(file.info(outfile)$size))
}
tryCatch({
    result <- withCallingHandlers(render(), warning=function(w) {
        notice(conditionMessage(w));invokeRestart("muffleWarning")
    })
    result$warnings <- unname(as.list(warnings))
    jsonlite::write_json(result,file.path(job$stage,"original-result.json"),auto_unbox=TRUE,digits=NA,pretty=TRUE)
},error=function(e) fail(conditionMessage(e)))
