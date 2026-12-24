# SPDX-License-Identifier: GPL-3.0-or-later
# Exercise exact boundary calls, including phases not seen in the two example datasets.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Expected JAVA JAR NEW")
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0",
          as.character(packageVersion("SeuratObject")) == "5.4.0")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
if (file.exists(args[3]) || !dir.create(args[3])) stop("Choose a new test directory")
out <- normalizePath(args[3])
i <- 0:11
s <- i %% 4 == 3
g <- i %% 4 == 1
x <- cbind(highS = s, highG = g, bothNegative = !(s | g),
           bothPositive = s | g, bothZero = 0, trend = 10 * i)
rownames(x) <- paste0("g", i)
s.genes <- c("g11", "g3", "g7")
g.genes <- c("g5", "g9", "g1")
obj <- CreateSeuratObject(counts = Matrix::Matrix(x, sparse = TRUE))
LayerData(obj, layer = "data") <- Matrix::Matrix(x, sparse = TRUE)
ref <- CellCycleScoring(obj, s.features = s.genes, g2m.features = g.genes,
                        nbin = 3L, ctrl = 4L, seed = 1L)[[]]
stopifnot(identical(as.character(ref$Phase[1:5]), c("S", "G2M", "G1", "Undecided", "Undecided")))
write.table(data.frame(gene = rownames(x), x), file.path(out, "matrix.tsv"),
            quote = FALSE, sep = "\t", row.names = FALSE)
write.table(data.frame(module = rep(c("G2M", "S"), each = 3), gene = c(g.genes, s.genes)),
            file.path(out, "modules.tsv"), quote = FALSE, sep = "\t", row.names = FALSE)
cmd <- c("-jar", shQuote(jar), "seurat-module", "cycle",
         "--expression", shQuote(file.path(out, "matrix.tsv")),
         "--modules", shQuote(file.path(out, "modules.tsv")), "--nbin", 3, "--ctrl", 4,
         "--out", shQuote(file.path(out, "result")), "--no-config", "--no-log")
stopifnot(system2(java, cmd) == 0L)
obs <- read.delim(file.path(out, "result", "scores.tsv"), stringsAsFactors = FALSE)
stopifnot(identical(obs$cell, rownames(ref)), identical(obs$Phase, as.character(ref$Phase)),
          all(obs$S.Score == ref$S.Score), all(obs$G2M.Score == ref$G2M.Score),
          all(obs$CC.Difference == ref$S.Score - ref$G2M.Score))
print(obs)
