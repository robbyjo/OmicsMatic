# Run only via verify.py, which checks the upstream source and study files before use.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2)
src <- function(name) file.path(args[1], name)
dest <- function(name) file.path(args[2], paste0(name, ".tsv"))
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(dplyr))
stopifnot(requireNamespace("tibble"), requireNamespace("progress"))
for (p in c("dplyr", "tibble", "Matrix", "progress"))
    cat(p, as.character(packageVersion(p)), "\n")
options(digits = 17, warn = 1)
save_table <- function(x, name) {
    write.table(x, dest(name), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# The workbook is not needed. Independently recover the interaction column axes
# from the original demonstration R objects, using R's own make.names rules.
counts <- readRDS(src("Lymphoma_count.rds"))
meta <- readRDS(src("Lymphoma.meta.rds"))
stopifnot(identical(rownames(meta), colnames(counts)), nrow(counts) == 949,
          ncol(counts) == 79364, !"RAMP2" %in% rownames(counts))
genes <- c(rownames(counts), "RAMP2")
stopifnot(!anyDuplicated(make.names(genes)))
cols <- names(readRDS(src("cell_cell_communication_res.rds")))
invisible(gc())
axis_names <- function(suffix) {
    pattern <- paste0("_", suffix, "$")
    sub(pattern, "", grep(pattern, cols, value = TRUE))
}
lookup <- function(suffix) genes[match(axis_names(suffix), make.names(genes))]
lig <- lookup("al")
rec <- lookup("ar")
stopifnot(!anyNA(lig), !anyNA(rec), length(lig) == 218, length(rec) == 194)
pairs <- expand.grid(ligand = lig, receptor = rec, stringsAsFactors = FALSE)
ids <- make.names(paste(pairs$ligand, pairs$receptor, sep = ":"))
stopifnot(!anyDuplicated(ids), identical(axis_names("a2b"), axis_names("b2a")))
observed <- pairs[match(axis_names("a2b"), ids), ]
stopifnot(nrow(observed) == 728, !anyNA(observed))
save_table(observed, "published")
save_table(data.frame(gene = genes), "panel")
save_table(data.frame(gene = rownames(counts)), "demo-panel")

# Separate expression benchmark. RAMP2 expression is absent from this object.
# Retain source gene order, with no barcode or subject identifier in the table.
lineage <- as.character(meta$major_lineage)
stopifnot(!anyNA(lineage), all(nzchar(lineage)))
take <- sort(unlist(lapply(unique(lineage), function(g) head(which(lineage == g), 48L))))
cells <- data.frame(cell_type = lineage[take], t(as.matrix(counts[, take])), check.names = FALSE)
stopifnot(identical(colnames(cells)[-1], rownames(counts)))
rownames(cells) <- NULL
save_table(cells, "cells")
rm(counts, meta)
invisible(gc())

source(src("rawParse.R"))
source(src("FindLR.R"))
load(src("LR_database.rda"))
stopifnot(nrow(database) == 2649, !any(as.matrix(database) == "NA", na.rm = TRUE))
write.table(database, dest("quoted"), sep = "\t", row.names = FALSE,
            quote = TRUE, qmethod = "double", na = "NA", fileEncoding = "UTF-8")
x <- rawParse(cells, top_genes = 50, stats = "mean")
y <- rawParse(cells, top_genes = 21, stats = "median")
save_table(x, "mean")
save_table(y, "median")

# Numerical controls for the two-input DEG branch, including the paired 0.0001 sentinel.
# These are fabricated measurements across the complete reference symbol set.
symbols <- unique(na.omit(c(as.character(database$Ligand.ApprovedSymbol),
                             as.character(database$Receptor.ApprovedSymbol))))
i <- seq_along(symbols)
a <- data.frame(gene = symbols, logFC = ifelse(i %% 3 == 0, 0.0001, (i %% 9 - 4) / 4),
                q.value = (i %% 11) / 16, cell_type = "A")
b <- data.frame(gene = symbols, logFC = ifelse(i %% 2 == 0, 0.0001, (i %% 7 - 3) / 2),
                q.value = (i %% 5) / 8, cell_type = "B")
a <- rbind(a, head(a, 25))
b <- rbind(b, head(a, 25))
save_table(a, "first")
save_table(b, "second")
for (type in c("checkpoint", "cytokine", "growth factor", "other")) {
    tag <- gsub(" ", "-", type)
    save_table(FindLR(x, datatype = "mean count", comm_type = type, database = database),
               paste0("mean-", tag))
    save_table(FindLR(a, b, datatype = "DEG", comm_type = type, database = database),
               paste0("deg-", tag))
}
