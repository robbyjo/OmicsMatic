# Make the original spacexr inputs from ordered, study-matched GEO integer counts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: adrenal_objects.R PREPARED_DIRECTORY NEW_OBJECT_DIRECTORY")
input <- args[[1L]]
out <- args[[2L]]
if (!dir.create(out, recursive = FALSE)) stop("Choose a new output directory")
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(spacexr))
stopifnot(as.character(packageVersion("spacexr")) == "2.2.1")

load_counts <- function(item) {
    path <- file.path(input, item)
    genes <- readLines(file.path(path, "genes.txt"))
    meta <- read.delim(file.path(path, "metadata.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    ints <- function(name) {
        f <- file.path(path, paste0(name, ".i32"))
        size <- file.size(f)
        stopifnot(size %% 4 == 0)
        readBin(f, integer(), n = size / 4, size = 4L, endian = "little")
    }
    m <- sparseMatrix(i = ints("indices"), p = ints("pointers"), x = ints("counts"),
                      dims = c(length(genes), nrow(meta)), index1 = FALSE,
                      dimnames = list(genes, meta$id))
    list(counts = m, meta = meta)
}

set.seed(117L)
ref <- load_counts("reference")
labels <- ref$meta$cell_type
labels[labels == "T/NK cells"] <- "T-NK cells"
reference <- Reference(ref$counts, factor(setNames(labels, ref$meta$id)))
saveRDS(reference, file.path(out, "Reference.rds"))
write.table(as.data.frame(table(reference@cell_types)), file.path(out, "reference-cell-counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
rm(ref, reference)
for (section in c("A1", "B1", "C1", "D1")) {
    section_data <- load_counts(section)
    coordinates <- section_data$meta[, c("x", "y")]
    rownames(coordinates) <- section_data$meta$id
    puck <- SpatialRNA(coordinates, section_data$counts)
    saveRDS(puck, file.path(out, paste0(section, ".rds")))
}
