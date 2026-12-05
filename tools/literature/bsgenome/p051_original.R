# Extract all published ATAC ranges and read their mm10 sequences with the original getSeq.
suppressPackageStartupMessages(library(BSgenome.Mmusculus.UCSC.mm10))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(rtracklayer))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
work <- normalizePath(args[1])
out <- normalizePath(args[2])
stopifnot(as.character(packageVersion("BSgenome")) == "1.80.0",
          as.character(packageVersion("BSgenome.Mmusculus.UCSC.mm10")) == "1.4.3")
genome <- BSgenome.Mmusculus.UCSC.mm10

# The deposited object has an outer GEO gzip layer around an R-compressed RDS.
study <- readRDS(file.path(work, "dogma.rds"))
atac <- attr(study, "assays")[["ATAC"]]
ranges <- attr(atac, "ranges")
counts <- attr(atac, "counts")
ids <- rownames(counts)
chrom <- as.character(seqnames(ranges))
start1 <- start(ranges)
end1 <- end(ranges)
stopifnot(nrow(counts) == length(ranges), length(ranges) == 53043L,
          identical(ids, paste(chrom, start1, end1, sep = "-")),
          anyDuplicated(ids) == 0L, all(as.character(strand(ranges)) == "*"))
present <- chrom %in% seqnames(genome)
original_error <- tryCatch({getSeq(genome, ranges); NA_character_}, error = conditionMessage)
stopifnot(!is.na(original_error), sum(!present) == 40L)
raw_aliases <- readLines(file.path(work, "originals", "mm10.chromAlias.txt"))
alias_rows <- strsplit(raw_aliases[!startsWith(raw_aliases, "#")], "\t", fixed = TRUE)
resolve <- function(id) {
    if (id %in% seqnames(genome)) return(id)
    hits <- Filter(function(x) id %in% x[-1], alias_rows)
    if (length(hits) != 1L || !(hits[[1]][1] %in% seqnames(genome))) stop("Unknown or ambiguous alias: ", id)
    hits[[1]][1]
}
mapping <- vapply(unique(chrom), resolve, character(1))
mapped <- unname(mapping[chrom])
mapped_ranges <- GRanges(mapped, IRanges(start1, end1), strand = "*")
seqs <- getSeq(genome, mapped_ranges)
names(seqs) <- ids
exact <- getSeq(genome, ranges[present])
# Compare the biological strings in row order across separately allocated XStringSet objects.
differences <- which(as.character(exact) != as.character(seqs[present]))
if (length(differences)) stop("Original mapped and literal sequences disagree at ", ids[present][differences[1]])
stopifnot(length(exact) == sum(present), all(width(seqs) == width(ranges)))
dest <- function(name) file.path(out, name)
writeXStringSet(seqs, dest("original-mapped.fa.gz"), compress = TRUE)
rows <- data.frame(name=ids, chrom=mapped, start=start1, end=end1, strand="*", stringsAsFactors=FALSE)
write.table(rows, dest("mapped-ranges.tsv"), quote=FALSE, row.names=FALSE, sep="\t")
rows$chrom <- chrom
write.table(rows, dest("literal-ranges.tsv"), quote=FALSE, row.names=FALSE, sep="\t")

# Decode the genome package's indexed 2bit file independently of BSgenome's GRanges dispatch.
two <- TwoBitFile(system.file("extdata", "single_sequences.2bit", package="BSgenome.Mmusculus.UCSC.mm10",
                               mustWork=TRUE))
fa <- file.path(work, "study-contigs.fa")
if (file.exists(fa)) stop("Supply a new FASTA path for the reference export")
for (id in unique(mapped)) {
    region <- GRanges(id, IRanges(1L, unname(seqlengths(genome)[id])))
    chr <- import(two, which=region)
    stopifnot(length(chr) == 1L, width(chr) == width(region))
    names(chr) <- id
    writeXStringSet(chr, fa, append=file.exists(fa), width=80)
}
alleles <- colSums(letterFrequency(seqs, c("A","C","G","T","N")))
stopifnot(sum(alleles) == sum(as.double(width(seqs))))
hits <- unique(chrom[!present])
summary <- list(paper="P051", accession="GSE266930", doi="10.1038/s41586-025-09807-0",
    BSgenome=as.character(packageVersion("BSgenome")), genome_data_package=as.character(packageVersion("BSgenome.Mmusculus.UCSC.mm10")),
    genome="mm10", study_atac_peaks=length(ranges), count_matrix_columns=ncol(counts), input_strand="*",
    input_feature_identifiers_agree_with_GRanges=TRUE, native_reference_export="rtracklayer::import(TwoBitFile)",
    unmodified_input_error=original_error, literal_reference_matches=sum(present),
    alias_rows=sum(!present), aliases=setNames(lapply(hits,function(id)
        list(ucsc_name=resolve(id), peaks=as.integer(sum(chrom==id)))), hits),
    all_literal_rows_identical_in_both_original_runs=TRUE, bases=sum(as.double(width(seqs))),
    base_counts=as.list(alleles), supplied_contigs=length(unique(mapped)),
    min_width=min(width(seqs)), max_width=max(width(seqs)), with_unknown_bases=sum(letterFrequency(seqs, "N") > 0))
write_json(summary, dest("P051-ORIGINAL.json"), pretty=TRUE, auto_unbox=TRUE, digits=NA)
