# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
skip <- function(text) { message(text); quit(status = 3L) }
for (pkg in c("jsonlite","pheatmap")) if (!requireNamespace(pkg, quietly = TRUE))
    skip(paste("Install", pkg, "in the selected Rscript library and retry."))
q <- jsonlite::fromJSON(args[1]); out <- args[2]
version <- utils::packageDescription("pheatmap", fields = "Version")
if (!is.null(q[["expected-version"]]) && q[["expected-version"]] != version)
    skip(paste("Installed pheatmap", version, "but requested", q[["expected-version"]], "Select the matching Rscript."))
options(digits = 17L)
notices <- character()
notice <- function(s) notices <<- unique(c(notices, s))

tab <- function(file) withCallingHandlers(
    utils::read.delim(file, sep = "\t", quote = "\"", comment.char = "", na.strings = NULL,
        colClasses = "character", check.names = FALSE, fill = FALSE, row.names = NULL,
        fileEncoding = "UTF-8", stringsAsFactors = FALSE), warning = function(w) stop(conditionMessage(w)))
ids <- function(x) {
    if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || anyDuplicated(x) || any(grepl("[[:cntrl:]]",x)))
        stop("Provide unique nonempty single-line IDs on each axis.")
    x
}
number <- function(x, purpose) {
    miss <- is.na(x) | trimws(x) %in% c("", "NA", "NaN")
    z <- suppressWarnings(as.numeric(x))
    if (any(!miss & !is.finite(z))) stop("Expected finite numbers or NA in ", purpose, ".")
    z[miss] <- NA_real_
    z
}
tsv <- function(x, file) {
    escape <- function(column) {
        result <- if (is.numeric(column)) sprintf("%.17g",column) else as.character(column)
        result[is.na(column)] <- "NA"
        quoted <- grepl("[\t\r\n\"]",result)
        result[quoted] <- paste0('"',gsub('"','""',result[quoted],fixed=TRUE),'"')
        result
    }
    header <- paste(escape(names(x)),collapse="\t")
    writeLines(c(header, do.call(paste,c(unname(lapply(x,escape)),sep="\t"))), file.path(out,file), useBytes=TRUE)
}
check_color <- function(x) {
    if (!length(x) || anyNA(x) || any(!nzchar(x))) stop("Supply nonempty R color names or hex color values.")
    grDevices::col2rgb(x,alpha=TRUE)
    x
}
canonical <- function(x) {
    channels <- grDevices::col2rgb(x,alpha=TRUE)
    rgb <- grDevices::rgb(channels[1,],channels[2,],channels[3,],maxColorValue=255)
    alpha <- channels[4,]
    rgb[alpha!=255L] <- paste0(rgb[alpha!=255L],sprintf("%02X",alpha[alpha!=255L]))
    rgb
}
read_values <- function(path) {
    if (grepl("\\.gz$",path,ignore.case=TRUE)) con <- gzfile(path,"rt",encoding="UTF-8")
    else con <- file(path,"rt",encoding="UTF-8")
    on.exit(close(con))
    trimws(readLines(con,warn=FALSE))
}
annotation <- function(axis,keys) {
    path <- q[[paste0(axis,"-annotations")]]
    if (is.null(path)) return(NULL)
    d <- tab(path)
    if (ncol(d)<2L || anyDuplicated(names(d)) || any(!nzchar(names(d)))) stop("Annotation inputs need an ID and named fields.")
    if (!setequal(ids(d[[1L]]),keys)) stop("Annotation IDs must match the ",axis," IDs exactly.")
    d <- d[match(keys,d[[1L]]),-1L,drop=FALSE]; rownames(d) <- keys
    numeric <- as.character(q[[paste0(axis,"-numeric")]])
    if (!all(numeric %in% names(d))) stop("Missing numeric ",axis," annotation column.")
    for (nm in names(d)) {
        if (nm %in% numeric) d[[nm]] <- number(d[[nm]],nm)
        else {
            d[[nm]][d[[nm]]==""] <- NA_character_
            d[[nm]] <- factor(d[[nm]])
        }
    }
    d
}

render <- function() {
    inputs <- tab(q$matrix)
    if (ncol(inputs)<2L || nrow(inputs)<1L) stop("Supply a nonempty numeric matrix with one ID column.")
    rr <- ids(inputs[[1L]]); cc <- ids(names(inputs)[-1L])
    m <- matrix(number(as.matrix(inputs[-1L]),"matrix"),nrow=length(rr),dimnames=list(rr,cc))
    ar <- annotation("row",rr); ac <- annotation("column",cc)
    call <- list(mat=m, scale=q$scale, cluster_rows=q[["cluster-rows"]], cluster_cols=q[["cluster-columns"]],
        clustering_distance_rows=q[["row-distance"]], clustering_distance_cols=q[["column-distance"]],
        clustering_method=q[["clustering-method"]], show_rownames=q[["show-rownames"]], show_colnames=q[["show-colnames"]],
        display_numbers=q[["display-numbers"]], angle_col=q[["angle-col"]], silent=TRUE, filename=file.path(out,"heatmap.pdf"))
    if (!is.null(ar)) call$annotation_row <- ar
    if (!is.null(ac)) call$annotation_col <- ac
    if (!is.null(q[["annotation-colors"]])) {
        pal <- tab(q[["annotation-colors"]])
        if (!identical(names(pal),c("annotation","value","color")) || !nrow(pal) ||
               anyDuplicated(pal[c("annotation","value")]) || any(!nzchar(pal$annotation)) || any(!nzchar(pal$value)))
            stop("Use a nonempty annotation,value,color TSV with one color per categorical level.")
        check_color(pal$color)
        all_fields <- c(names(ar),names(ac))
        outcol <- list()
        for (name in unique(pal$annotation)) {
            if (!name %in% all_fields) stop("Unknown annotation color field: ",name)
            present <- c(if(name %in% names(ar)) list(ar[[name]]), if(name %in% names(ac)) list(ac[[name]]))
            if (!all(vapply(present,is.factor,logical(1)))) stop("Explicit annotation colors require a categorical field: ",name)
            vals <- unique(unlist(lapply(present,levels),use.names=FALSE))
            selected <- pal[pal$annotation==name,,drop=FALSE]
            if (!all(vals %in% selected$value)) stop("Missing annotation color for an observed level in ",name)
            outcol[[name]] <- stats::setNames(selected$color,selected$value)
        }
        call$annotation_colors <- outcol
    }
    if (!is.null(q$colors)) call$color <- check_color(read_values(q$colors))
    else if (q$palette=="p040") call$color <- grDevices::colorRampPalette(c("#005f73","white","#ae2012"))(100)
    if (!is.null(q$breaks)) {
        breaks <- number(read_values(q$breaks),"breaks")
        ncolors <- if (is.null(call$color)) 100L else length(call$color)
        if (length(breaks)!=ncolors+1L || anyNA(breaks) || any(diff(breaks)<=0))
            stop("Supply one more finite, strictly increasing break than palette colors.")
        call$breaks <- breaks
    }
    if (!is.null(q[["na-color"]])) call$na_col <- check_color(q[["na-color"]])
    if (!is.null(q$title)) call$main <- q$title
    if (!is.null(q$width)) call$width <- q$width
    if (!is.null(q$height)) call$height <- q$height
    if ((length(rr)<2L && call$cluster_rows) || (length(cc)<2L && call$cluster_cols))
        stop("Clustering requires at least two entries per axis; disable clustering for a singleton axis.")
    drawn <- do.call(pheatmap::pheatmap,call)
    order_r <- if (inherits(drawn$tree_row,"hclust")) drawn$tree_row$order else seq_along(rr)
    order_c <- if (inherits(drawn$tree_col,"hclust")) drawn$tree_col$order else seq_along(cc)
    block <- drawn$gtable$grobs[[which(drawn$gtable$layout$name=="matrix")]]
    rects <- Filter(function(g) inherits(g,"rect"),as.list(block$children))
    if (length(rects)!=1L) stop("Original pheatmap did not return one matrix rectangle grob.")
    fill <- rects[[1L]]$gp$fill
    if (!identical(dimnames(fill),list(rr[order_r],cc[order_c]))) stop("Drawn color labels differ from the original clustering orders.")
    fills <- matrix(canonical(as.vector(fill)),nrow=nrow(m),dimnames=dimnames(fill))
    scaled <- if (q$scale=="none") m else getFromNamespace("scale_mat","pheatmap")(m,q$scale)
    if (any(is.finite(m) & !is.finite(scaled)))
        notice("Scaling produced undefined values in originally finite cells; those cells have the original missing-value color.")
    ordered <- scaled[order_r,order_c,drop=FALSE]
    save_matrix <- function(x,file) {
        d <- as.data.frame(x,stringsAsFactors=FALSE,optional=TRUE)
        tsv(data.frame(id=rownames(x), d, check.names=FALSE),file)
    }
    save_matrix(ordered,"matrix.tsv"); save_matrix(fills,"colors.tsv")
    tsv(data.frame(position=seq_along(rr),id=rr[order_r]),"row-order.tsv")
    tsv(data.frame(position=seq_along(cc),id=cc[order_c]),"column-order.tsv")
    list(operation="render-original",pheatmap_version=version,r_version=as.character(getRversion()),
         rows=length(rr),columns=length(cc),scale=q$scale,rows_clustered=call$cluster_rows,columns_clustered=call$cluster_cols,
         rendered_colors="matrix rectangle grob from the original drawing",warnings=as.list(notices))
}
info <- withCallingHandlers(render(),warning=function(w) {
    notice(conditionMessage(w)); invokeRestart("muffleWarning")
})
info$warnings <- as.list(notices)
jsonlite::write_json(info,file.path(out,"runtime.json"),pretty=TRUE,auto_unbox=TRUE)
