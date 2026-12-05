# SPDX-License-Identifier: GPL-3.0-or-later
arguments <- commandArgs(trailingOnly = TRUE)
opt <- as.list(arguments[seq(2, length(arguments), 2)])
names(opt) <- sub("^--", "", arguments[seq(1, length(arguments), 2)])
if (!is.null(opt[["r-library"]])) .libPaths(c(opt[["r-library"]], .libPaths()))
skip <- function(message) {
    cat("SKIP3.", message, "\n", file = stderr())
    quit(save = "no", status = 3L)
}
need <- function(package, version = NULL) {
    if (!requireNamespace(package, quietly = TRUE))
        skip(paste("Install", package, if (!is.null(version)) version, "in the selected R library."))
    if (!is.null(version) && as.character(utils::packageVersion(package)) != version)
        skip(paste("Select the library containing", package, version, "before rerunning."))
}
for (pkg in c("GenomicRanges", "IRanges", "jsonlite", "digest")) need(pkg)
need("Gviz", opt$version)

read_table <- function(path) {
    utils::read.delim(path, header = TRUE, sep = "\t", quote = "", comment.char = "",
        check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character",
        na.strings = character(), fileEncoding = "UTF-8")
}
number <- function(x) { as.numeric(replace(x, x == "NA", NA_character_)) }
optional_id <- function(x) replace(x, x == "", NA_character_)
range_of <- function(chrom, start, end, strand = "*") {
    GenomicRanges::GRanges(seqnames = chrom, ranges = IRanges::IRanges(as.integer(start), as.integer(end)),
        strand = if (length(start) == 0L) character() else strand)
}
locus <- range_of(opt$chrom, opt$from, opt$to)
from <- as.integer(opt$from)
to <- as.integer(opt$to)
fusion <- identical(opt$profile, "p227-fusion")
gene_labels <- fusion || identical(opt[["gene-labels"]], "true")
collapse_transcripts <- if (fusion || identical(opt[["collapse-transcripts"]], "meta")) "meta" else "none"
notes <- character()
warn <- function(message) notes <<- unique(c(notes, message))
options(ucscChromosomeNames = FALSE)

# The width and color of each P153 link follow the authors' make_expanded_tracks.
# The input table is already selected. The display threshold does not discard scores.
make_links <- function(d, name, scored) {
    need("GenomicInteractions", if (scored) "1.36.0" else NULL)
    scores <- number(d$score)
    if (scored) {
        ord <- order(scores, method = "radix")
        d <- d[ord,,drop = FALSE]
        scores <- scores[ord]
    }
    a <- range_of(d$chrom, d$start, d$end, if ("strand" %in% names(d)) d$strand else "*")
    b <- range_of(d$chrom2, d$start2, d$end2, if ("strand2" %in% names(d)) d$strand2 else "*")
    if (scored) S4Vectors::mcols(a)$score <- scores
    if (!length(a)) {
        GenomeInfoDb::seqlevels(a) <- opt$chrom
        GenomeInfoDb::seqlevels(b) <- opt$chrom
    }
    if (!scored) {
        gi <- GenomicInteractions::GenomicInteractions(a, b, counts = rep.int(1L, length(a)))
        return(GenomicInteractions::InteractionTrack(gi, chromosome = opt$chrom, name = name))
    }
    threshold <- as.numeric(opt[["link-threshold"]])
    scaled <- pmax(0, (log10(scores) - log10(threshold)) / (1 - log10(threshold)))
    gi <- GenomicInteractions::GenomicInteractions(a, b, fdr = 1 - 2 * scaled)
    track <- GenomicInteractions::InteractionTrack(gi, chromosome = opt$chrom, start = from, end = to, name = name)
    blend <- pmin(1, pmax(0, (scores - threshold) / (1 - threshold)))
    light <- grDevices::col2rgb("#e9d3ea")[,1] / 255
    dark <- grDevices::col2rgb("#430b4e")[,1] / 255
    colors <- vapply(blend, function(f) {
        rgb <- light + (dark - light) * f
        grDevices::rgb(rgb[1], rgb[2], rgb[3])
    }, character(1), USE.NAMES = FALSE)
    if (!length(colors)) colors <- "#e9d3ea"
    Gviz::displayPars(track) <- list(plot.outside = FALSE, col.interactions = colors,
        col.anchors.line = colors, col.anchors.fill = colors, interaction.dimension = "width",
        interaction.measure = "fdr")
    track
}

coords <- function(gr) {
    data.frame(chrom = as.character(GenomicRanges::seqnames(gr)), start = as.integer(BiocGenerics::start(gr)),
               end = as.integer(BiocGenerics::end(gr)), stringsAsFactors = FALSE)
}
in_locus <- function(x) x$chrom == opt$chrom & x$start <= to & x$end >= from
input_coords <- function(d) data.frame(chrom = d$chrom, start = as.integer(d$start), end = as.integer(d$end))

# Gviz may sort input ranges. Compare multisets of complete rows so the correspondence
# of a genomic position to its features or values, including multiplicity, is checked.
check_rows <- function(expected, actual, name) {
    ordered <- function(df) {
        df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
        if (nrow(df)) df <- df[do.call(order, c(unname(as.list(df)), list(method = "radix"))),,drop = FALSE]
        rownames(df) <- NULL
        df
    }
    if (!identical(ordered(expected), ordered(actual))) {
        stop(paste("Constructed Gviz ranges or data disagree with the input for", name,
                   "(expected", nrow(expected), "rows, obtained", nrow(actual), ")."))
    }
}

feature_count <- function(path) {
    conn <- gzfile(path, "rt")
    on.exit(close(conn))
    count <- 0
    repeat {
        lines <- readLines(conn, n = 50000L, warn = FALSE)
        if (!length(lines)) break
        lines <- lines[startsWith(lines, paste0(opt$chrom, "\t"))]
        if (!length(lines)) next
        fields <- strsplit(lines, "\t", fixed = TRUE)
        count <- count + sum(vapply(fields, function(f) length(f) >= 5 && f[3] == "exon" &&
            as.integer(f[4]) <= to && as.integer(f[5]) >= from, logical(1)))
    }
    count
}

audit_track <- function(track, kind, d, source, name) {
    if (kind == "axis") return(c(objects=0, visible=0, source=0))
    if (kind %in% c("links","p153-links")) {
        expected <- input_coords(d)
        expected$start2 <- as.integer(d$start2)
        expected$end2 <- as.integer(d$end2)
        expected$strand <- if ("strand" %in% names(d)) d$strand else rep("*", nrow(d))
        expected$strand2 <- if ("strand2" %in% names(d)) d$strand2 else rep("*", nrow(d))
        use <- in_locus(expected) | (expected$start2 <= to & expected$end2 >= from)
        if (kind == "p153-links") {
            threshold <- as.numeric(opt[["link-threshold"]])
            expected$weight <- 1 - 2 * pmax(0, (log10(number(d$score)) - log10(threshold)) / (1 - log10(threshold)))
            expected$score <- number(d$score)
            expected <- expected[use,,drop=FALSE]
        } else expected$weight <- rep(1, nrow(d))
        gi <- track@giobject
        anchor1 <- GenomicInteractions::anchorOne(gi)
        anchor2 <- GenomicInteractions::anchorTwo(gi)
        a <- coords(anchor1)
        b <- coords(anchor2)
        if (!identical(a$chrom, b$chrom)) stop("Unexpected trans anchor after cis construction.")
        actual <- a
        actual$start2 <- b$start
        actual$end2 <- b$end
        actual$strand <- as.character(BiocGenerics::strand(anchor1))
        actual$strand2 <- as.character(BiocGenerics::strand(anchor2))
        actual$weight <- as.numeric(if (kind == "p153-links") gi$fdr else GenomicInteractions::interactionCounts(gi))
        if (kind == "p153-links") actual$score <- as.numeric(gi$anchor1.score)
        # GenomicInteractions may orient its two anchors; compare canonical undirected pairs.
        orient <- function(x) {
            swap <- x$start2 < x$start | (x$start2 == x$start & x$end2 < x$end)
            x[swap,c("start","end","strand","start2","end2","strand2")] <- x[swap,c("start2","end2","strand2","start","end","strand")]
            x
        }
        check_rows(orient(expected), orient(actual), name)
        return(c(objects=nrow(actual), visible=sum(in_locus(a) | in_locus(b)), source=sum(use)))
    }
    checked <- track
    if (startsWith(class(track)[1L], "Reference")) {
        gviz_subset <- get("subset", envir = asNamespace("Gviz"), inherits = TRUE)
        checked <- gviz_subset(track, from = from, to = to, chromosome = opt$chrom)
    }
    gr <- checked@range
    actual <- coords(gr)
    visible <- sum(in_locus(actual))
    if (kind == "alignments") {
        need("Rsamtools")
        n <- sum(Rsamtools::countBam(source, param = Rsamtools::ScanBamParam(which = locus))$records)
    } else if (kind == "gene-gtf") {
        n <- feature_count(source)
    } else {
        expected <- if (kind == "bigwig") coords(d) else input_coords(d)
        n <- sum(in_locus(expected))
        if (kind == "gene" || kind == "annotation") {
            expected$strand <- d$strand
            actual$strand <- as.character(BiocGenerics::strand(gr))
            cols <- if (kind == "gene") c("gene","transcript","exon","symbol","feature","id") else "id"
            for (col in cols) {
                expected[[col]] <- if (kind == "gene" && col == "id") d$exon else d[[col]]
                actual[[col]] <- as.character(S4Vectors::mcols(gr)[[col]])
            }
        } else {
            values <- if (kind == "bigwig") matrix(as.numeric(d$score), ncol=1L) else
                as.matrix(as.data.frame(lapply(d[-(1:3)], number), check.names=FALSE))
            data <- t(checked@data)
            if (nrow(values) > 0L && !identical(dim(values), dim(data))) stop(paste("Incorrect Gviz signal dimensions for", name))
            if (nrow(values) > 0L) {
                if (kind == "heatmap" && !identical(colnames(data), names(d)[-(1:3)]))
                    stop(paste("Gviz changed the heatmap sample names for", name))
                for (j in seq_len(ncol(values))) {
                    col <- paste0("signal_",j)
                    expected[[col]] <- as.numeric(values[,j])
                    actual[[col]] <- as.numeric(data[,j])
                }
            }
        }
        check_rows(expected, actual, name)
    }
    if (n > 0 && visible == 0) stop(paste("Empty Gviz track", name, "despite overlapping source records; verify the chromosome, coordinate system and track inputs."))
    c(objects=nrow(actual), visible=visible, source=n)
}

main <- function() {
    m <- read_table(opt$tracks)
    row_count <- nrow(m)
    tracks <- vector("list", row_count)
    object_rows <- object_locus_rows <- numeric(row_count)
    chromosome <- opt$chrom
    genome <- opt$genome
    if (!dir.create(opt$out)) stop("Use a new writable output directory.")
    for (i in seq_len(row_count)) {
        kind <- m$kind[i]
        name <- m$name[i]
        d <- NULL
        source <- m$file[i]
        common <- list(name = name, chromosome = chromosome, genome = genome)
        if (kind == "axis") {
            track <- Gviz::GenomeAxisTrack(name = name)
        } else if (kind == "alignments") {
            settings <- if (fusion) list(isPaired = TRUE, fontfamily = "sans",
                fontfamily.title = "sans", rotation.title = 90, col.title = "#3A3A3A",
                col.axis = "#3A3A3A", lwd.coverage = 1, fill.coverage = "#023471",
                col.coverage = "#023471", col.sashimi = "#8E98BD", coverageHeight = 10,
                sashimiHeight = 10, lwd.sashimiMax = 4) else list()
            track <- do.call(Gviz::AlignmentsTrack, c(list(range = source, start = from, end = to), common, settings))
        } else if (kind == "bigwig") {
            need("rtracklayer")
            bw <- rtracklayer::import(rtracklayer::BigWigFile(source), which = locus)
            d <- bw
            m$locus_rows[i] <- as.character(length(bw))
            track <- do.call(Gviz::DataTrack, c(list(range = bw, data = as.numeric(bw$score), type = "histogram"), common))
        } else {
            if (kind != "gene-gtf") d <- read_table(source)
            if (kind == "gene") {
                d$exon <- optional_id(d$exon)
                d$symbol <- optional_id(d$symbol)
            }
            if (kind %in% c("gene","gene-gtf")) {
                settings <- if (fusion) list(stacking = "squish", showId = TRUE, geneSymbol = TRUE,
                    rotation.title = 90, col.title = "#3A3A3A", fill = "#7D7D7D", col = "#7D7D7D")
                    else list(transcriptAnnotation = "symbol", showId = gene_labels,
                        collapseTranscripts = if (collapse_transcripts == "meta") "meta" else FALSE)
                if (kind == "gene-gtf") {
                    args <- list(range = source)
                } else {
                    exons <- range_of(d$chrom, d$start, d$end, d$strand)
                    if (!length(exons)) GenomeInfoDb::seqlevels(exons) <- chromosome
                    GenomeInfoDb::genome(exons) <- genome
                    S4Vectors::mcols(exons) <- S4Vectors::DataFrame(gene = d$gene, transcript = d$transcript,
                        exon = d$exon, id = d$exon, symbol = d$symbol, feature = d$feature)
                    args <- list(range = exons)
                }
                track <- do.call(Gviz::GeneRegionTrack, c(args, common, settings))
            } else if (kind == "annotation") {
                track <- do.call(Gviz::AnnotationTrack, c(list(start = as.integer(d$start), end = as.integer(d$end),
                    strand = d$strand, id = d$id, showFeatureId = TRUE, featureAnnotation = "id"), common))
            } else if (kind %in% c("links","p153-links")) {
                track <- make_links(d, name, kind == "p153-links")
            } else if (kind %in% c("signal","points","heatmap")) {
                values <- t(as.matrix(as.data.frame(lapply(d[-(1:3)], number), check.names = FALSE)))
                rownames(values) <- colnames(d)[-(1:3)]
                type <- switch(kind, signal = "histogram", points = "p", heatmap = "heatmap")
                track <- do.call(Gviz::DataTrack, c(list(start = as.integer(d$start), end = as.integer(d$end),
                    data = values, type = type), common))
            } else stop(paste("Unknown kind", kind))
        }
        metrics <- audit_track(track, kind, d, source, name)
        object_rows[i] <- metrics["objects"]
        object_locus_rows[i] <- metrics["visible"]
        if (m$input_rows[i] == "-1") m$locus_rows[i] <- as.character(metrics["source"])
        if (metrics["visible"] == 0 && kind != "axis") {
            warn(paste("No supplied intervals overlap the requested locus for track", name,
                ". Check coordinates, assembly and chromosome labels."))
        }
        tracks[[i]] <- track
    }
    summary <- data.frame(track_index = seq_len(row_count), name = m$name, kind = m$kind,
        class = vapply(tracks, function(track) class(track)[1L], character(1)),
        input_rows = m$input_rows, chrom_rows = m$chrom_rows, locus_rows = m$locus_rows,
        object_rows = object_rows, object_locus_rows = object_locus_rows)
    plot_tracks <- tracks
    if (!is.null(opt$highlights)) {
        hi <- read_table(opt$highlights)
        hargs <- list(trackList = tracks, start = as.integer(hi$start), end = as.integer(hi$end),
                      chromosome = chromosome)
        if (fusion) hargs <- c(hargs, list(col = "#00C750", fill = "#00C750", inBackground = TRUE, lwd = 0))
        plot_tracks <- list(do.call(Gviz::HighlightTrack, hargs))
    }
    if (fusion) warn(paste("The published fusion script uses a title background variable without defining its value.",
                          "This render uses the installed Gviz title background; inspect the plot when comparing styles."))
    draw_args <- list(trackList = plot_tracks, chromosome = chromosome, from = from, to = to)
    if (fusion) draw_args <- c(draw_args, list(type = c("coverage","sashimi"), collapseTranscripts = "meta",
        transcriptAnnotation = "transcript", cex.main = 2, title.width = 1, cex.title = 0.8,
        sizes = c(.2,.8), margin = .5, innerMargin = .3))
    image_name <- paste0("plot.", opt$format)
    image <- file.path(opt$out, image_name)
    width <- as.numeric(opt$width)
    height <- as.numeric(opt$height)
    if (opt$format == "png") {
        if (!capabilities("cairo")) skip("Install an R build with Cairo PNG device support, or choose --format pdf.")
        grDevices::png(image, width = width, height = height, units = "in", res = as.integer(opt$dpi), type = "cairo")
    } else {
        grDevices::pdf(image, width = width, height = height, useDingbats = FALSE)
    }
    device <- grDevices::dev.cur()
    on.exit(if (device %in% grDevices::dev.list()) grDevices::dev.off(device), add = TRUE)
    do.call(Gviz::plotTracks, draw_args)
    grDevices::dev.off(device)
    utils::write.table(summary, file.path(opt$out,"tracks.tsv"), sep = "\t", quote = FALSE,
                       row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
    saveRDS(plot_tracks, file.path(opt$out,"track-objects.rds"))
    products <- c(image_name,"tracks.tsv","track-objects.rds")
    sums <- vapply(products, function(file) digest::digest(file = file.path(opt$out,file),
        algo = "sha256", serialize = FALSE), character(1), USE.NAMES = FALSE)
    result <- list(status = if (length(notes)) "completed-with-warnings" else "completed",
        warnings = as.list(notes), version = as.character(utils::packageVersion("Gviz")),
        R = R.version.string, profile = opt$profile, format = opt$format, genome = genome, chrom = chromosome,
        from = from, to = to, width_inches = width, height_inches = height, dpi = as.integer(opt$dpi),
        track_count = row_count, link_threshold = as.numeric(opt[["link-threshold"]]),
        gene_labels = gene_labels, collapse_transcripts = collapse_transcripts,
        coordinate_system = "one-based closed", outputs_sha256 = as.list(setNames(sums, products)))
    if (any(m$kind %in% c("links","p153-links"))) {
        result$GenomicInteractions <- as.character(utils::packageVersion("GenomicInteractions"))
    }
    jsonlite::write_json(result, file.path(opt$out,"run.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
}
tryCatch(withCallingHandlers(main(), warning = function(w) {
    warn(conditionMessage(w))
    invokeRestart("muffleWarning")
}), error = function(e) {
    cat("FAIL2.", conditionMessage(e), "\n", file = stderr())
    quit(save = "no", status = 2L)
})
