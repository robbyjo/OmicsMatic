# Check the separately released reduced GEUVADIS objects against the Bioconductor package.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
originals <- normalizePath(args[[1]])
archive <- file.path(originals, "GeuvadisTranscriptExpr_1.34.0.tar.gz")
suppressPackageStartupMessages(library(GenomicRanges))
member <- function(name) {
    con <- pipe(paste("tar -xOf", shQuote(archive), shQuote(paste0("GeuvadisTranscriptExpr/", name))), "rb")
    on.exit(close(con))
    readBin(con, "raw", n = 20000000L)
}
for (name in c("counts", "genotypes", "gene_ranges", "snp_ranges")) {
    raw <- member(paste0("data/", name, ".rda"))
    con <- rawConnection(memDecompress(raw, "unknown"))
    env <- new.env()
    key <- load(con, envir = env)
    close(con)
    primary <- env[[key]]
    deposited <- readRDS(file.path(originals, paste0(name, ".rds")))
    if (name %in% c("counts", "genotypes")) {
        stopifnot(identical(primary, deposited))
        cat(name, nrow(primary), ncol(primary), "identical data frames\n")
    } else {
        stopifnot(identical(as.character(seqnames(primary)), as.character(seqnames(deposited))),
                  identical(start(primary), start(deposited)), identical(end(primary), end(deposited)),
                  identical(as.character(strand(primary)), as.character(strand(deposited))))
        cat(name, length(primary), "identical ordered chromosome, start, end and strand\n")
    }
}
primary_ids <- strsplit(rawToChar(member("inst/extdata/gene_id_subset.txt")), "\n", fixed = TRUE)[[1]]
deposited_ids <- readRDS(file.path(originals, "gene_id_subset.rds"))
stopifnot(length(primary_ids) == 50L, all(grepl("^ENSG", primary_ids)),
          length(deposited_ids) == 46L, all(grepl("^FBgn", deposited_ids)),
          length(intersect(primary_ids, deposited_ids)) == 0L)
cat("The 46 FlyBase identifiers were excluded. Only the 50 original human identifiers enter eligibility.\n")
