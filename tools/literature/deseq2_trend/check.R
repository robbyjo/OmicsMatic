# Run from a clean directory with Rscript --vanilla /absolute/path/to/check.R EPICC_DIR epicc-ref trend-only
# The public EPICC inputs are listed in docs/literature/deseq2-vst/RESULTS.json.
here <- getwd()
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE))
ref <- file.path(dirname(normalizePath(script)), "..", "deseq2_vst")
genes <- function(x, path) {
  m <- mcols(x)
  write.table(data.frame(gene=rownames(x), baseMean=m$baseMean,
                         dispGeneEst=m$dispGeneEst, dispGeneIter=m$dispGeneIter),
              path, sep="\t", quote=FALSE, row.names=FALSE)
}
stopifnot(identical(commandArgs(TRUE)[3], "trend-only"), dir.create("ctrl"))
setwd("ctrl")
source(file.path(ref, "control.R"))
stopifnot(identical(rownames(dds),row.names(raw)))
genes(estimateDispersionsGeneEst(dds),"grouped-genes.tsv")
design(dds) <- ~1
blind <- estimateDispersionsGeneEst(dds)
genes(blind,"blind-genes.tsv")
genes(estimateDispersionsGeneEst(dds[selected,]),"fast-genes.tsv")
genes(estimateDispersionsGeneEst(other),"positive-genes.tsv")
mat(assay(varianceStabilizingTransformation(other,fitType="mean")), "positive-mean.tsv")
for (kind in c("mean","parametric")) {
  x <- estimateDispersionsFit(blind,fitType=kind)
  f <- dispersionFunction(x)
  stopifnot(identical(attr(f,"fitType"),kind))
  v <- if (kind=="mean") c(mean=attr(f,"mean")) else attr(f,"coefficients")
  tab(data.frame(fit=kind,parameter=names(v),value=sprintf("%.17g",v)),paste0(kind,"-trend.tsv"))
}
setwd(here)
source(file.path(ref, "reference.R"))
genes(dds,"epicc-genes.tsv")
