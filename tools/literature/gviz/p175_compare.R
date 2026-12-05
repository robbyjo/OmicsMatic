# Independently construct P175 locus tracks from the original workbook, CSV and UCSC coordinates.
# Usage: Rscript p175_compare.R <inputs> <new controls dir> [<directory of packaged rsID result dirs>]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2L, 3L))
suppressPackageStartupMessages(library(Gviz))
stopifnot(as.character(packageVersion("Gviz")) == "1.46.1")
options(ucscChromosomeNames = FALSE)
Sys.setlocale("LC_COLLATE", "C")
input <- args[[1]]
out <- args[[2]]
if (!dir.create(out)) stop("Use an unused output directory")
models <- list(rs34401996 = c("chr2", "185890515"), rs2072114 = c("chr11", "61837743"))

point_track <- function(pos, y, chromosome, label) {
    points <- unique(data.frame(pos = as.integer(pos), value = as.numeric(y)))
    points <- points[is.finite(points$value), , drop = FALSE]
    points <- points[order(points$pos, points$value), , drop = FALSE]
    value <- matrix(points$value, nrow = 1, dimnames = list("value", NULL))
    track <- DataTrack(start = points$pos, end = points$pos, data = value, type = "p", genome = "hg38",
              chromosome = chromosome, name = label)
    stopifnot(nrow(points) > 0, length(track@range) == nrow(points))
    track
}

genes <- function(chromosome, left, right) {
    ref <- jsonlite::fromJSON(file.path(input, paste0("refseq-", chromosome, ".json")))$ncbiRefSeqCurated
    ex <- do.call(rbind, lapply(seq_len(nrow(ref)), function(i) {
        row <- ref[i, ]
        starts <- as.integer(strsplit(row$exonStarts, ",", fixed = TRUE)[[1]]) + 1L
        ends <- as.integer(strsplit(row$exonEnds, ",", fixed = TRUE)[[1]])
        stopifnot(length(starts) == row$exonCount, length(ends) == row$exonCount)
        data.frame(start = starts, end = ends, strand = row$strand, gene = row$name2,
                   transcript = row$name, exon = paste0(row$name, ".", seq_along(ends)))
    }))
    ex <- ex[ex$end >= left & ex$start <= right, , drop = FALSE]
    ex <- ex[do.call(order, ex), , drop = FALSE]
    track <- GeneRegionTrack(rstarts = ex$start, rends = ex$end, strand = ex$strand, gene = ex$gene,
        transcript = ex$transcript, exon = ex$exon, symbol = ex$gene, feature = rep("exon", nrow(ex)),
        name = "RefSeq curated", chromosome = chromosome, genome = "hg38",
        transcriptAnnotation = "symbol", showId = TRUE, collapseTranscripts = "meta")
    stopifnot(nrow(ex) > 0L, length(track@range) == nrow(ex),
              identical(sort(start(track@range)), sort(as.integer(ex$start))),
              identical(sort(end(track@range)), sort(as.integer(ex$end))))
    track
}

records <- list()
for (rs in names(models)) {
    spec <- models[[rs]]
    chromosome <- spec[[1]]
    position <- as.integer(spec[[2]])
    left <- position - 400000L
    right <- position + 399999L
    sheet <- paste0(chromosome, "_", position, "-", rs)
    table <- as.data.frame(readxl::read_excel(file.path(input, "table-s7.xlsx"), sheet = sheet,
                                              col_types = "text", .name_repair = "minimal"))
    at <- as.integer(sub("^chr[0-9]+_", "", table[["#Uploaded_variation"]]))
    ld <- as.numeric(table$r2)
    idx <- at >= left & at <= right & ld > 0.5
    stopifnot(!anyNA(idx), unique(ld[at == position]) == 1)
    cadd_text <- table$CADD_PHRED
    cadd_text[cadd_text %in% c("-", "", "NA", ".")] <- NA_character_
    phred <- as.numeric(cadd_text)
    tracks <- list(GenomeAxisTrack(name = "Coordinates"), point_track(at[idx], ld[idx], chromosome, "Table S7 LD"),
                   point_track(at[idx], phred[idx], chromosome, "Table S7 CADD"))
    if (rs == "rs34401996") {
        s8 <- read.csv(file.path(input, "table-s8.csv"), check.names = FALSE)
        keep <- s8$POS >= left & s8$POS <= right & is.finite(s8$R2)
        stopifnot(s8$R2[s8$POS == position] == 0.644933)
        tracks[[4]] <- point_track(s8$POS[keep], s8$R2[keep], chromosome, "Table S8 R2")
    }
    tracks[[length(tracks) + 1L]] <- genes(chromosome, left, right)
    pdf(file.path(out, paste0(rs, ".pdf")), width = 14, height = 9, useDingbats = FALSE)
    drawn <- plotTracks(tracks, chromosome = chromosome, from = left, to = right)
    dev.off()
    boxes <- sum(vapply(drawn, function(track) {
        if (!is(track, "GeneRegionTrack") || is.null(track@imageMap)) return(0L)
        as.integer(nrow(track@imageMap@coords))
    }, integer(1)))
    stopifnot(boxes > 0)
    info <- list(drawn_gene_boxes = boxes, source_sheet_rows = nrow(table), within_window_above_cutoff = sum(idx),
                 source_track_classes = lapply(tracks, function(t) class(t)[1L]))
    if (length(args) == 3L) {
        observed <- readRDS(file.path(args[[3]], rs, "results", "track-objects.rds"))
        stopifnot(length(observed) == length(tracks))
        info$compared <- lapply(seq_along(tracks), function(i) {
            truth <- tracks[[i]]
            actual <- observed[[i]]
            stopifnot(identical(class(actual), class(truth)), identical(methods::slot(actual, "name"), methods::slot(truth, "name")))
            if (is(truth, "GenomeAxisTrack")) return(list(kind = class(truth)[1L]))
            a <- methods::slot(actual, "range")
            b <- methods::slot(truth, "range")
            stopifnot(identical(start(a), start(b)), identical(end(a), end(b)),
                      identical(as.character(seqnames(a)), as.character(seqnames(b))))
            result <- list(kind = class(truth)[1L], positions_compared = length(b))
            if (is(truth, "DataTrack")) {
                observed_value <- methods::slot(actual, "data")
                source_value <- methods::slot(truth, "data")
                stopifnot(identical(dim(observed_value), dim(source_value)))
                diff <- max(abs(observed_value - source_value))
                stopifnot(is.finite(diff), diff <= 1e-12)
                result$maximum_absolute_difference <- diff
            } else {
                stopifnot(identical(as.character(strand(a)), as.character(strand(b))),
                          identical(as.data.frame(mcols(a)), as.data.frame(mcols(b))))
                stopifnot(identical(displayPars(actual)$collapseTranscripts, displayPars(truth)$collapseTranscripts))
            }
            result
        })
    }
    records[[rs]] <- info
}
jsonlite::write_json(records, file.path(out, "source-comparison.json"), auto_unbox = TRUE,
                     pretty = TRUE, digits = NA)
