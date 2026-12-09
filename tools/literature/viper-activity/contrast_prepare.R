# Prepare the three untreated P134 cell lines and independent two-sample references.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript contrast_prepare.R REFERENCES NEW_OUTPUT")
refs <- args[1]
out <- args[2]
if (dir.exists(out) || !dir.create(out)) stop("Supply a new output directory")
options(digits=17)
tsv <- function(x, path) write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, na="NaN")
counts <- as.matrix(read.delim(file.path(refs,"counts.tsv"), row.names=1, check.names=FALSE))
meta <- read.delim(file.path(refs,"samples.tsv"), check.names=FALSE, stringsAsFactors=FALSE)
stopifnot(nrow(counts)==25448L, identical(colnames(counts), meta$sample),
          identical(as.integer(table(meta$cell_line)), rep(3L,3)), all(is.finite(counts)), all(counts >= 0))
library.size <- colSums(counts)
positive <- rowSums(counts > 0) == ncol(counts)
log.counts <- log(counts[positive,,drop=FALSE])
log.ratio <- sweep(log.counts, 1, rowMeans(log.counts))
size.factor <- exp(apply(log.ratio, 2, median))
log.cpm <- log2(1 + sweep(counts, 2, library.size / 1e6, "/"))
log.ratio.normalized <- log2(1 + sweep(counts, 2, size.factor, "/"))
tsv(data.frame(sample=meta$sample, library_size=as.vector(library.size),
               median_ratio_factor=as.vector(size.factor), all_positive_genes=sum(positive)),
    file.path(out,"normalization.tsv"))

reference <- function(a, b) {
    ma <- rowMeans(a)
    mb <- rowMeans(b)
    na <- ncol(a)
    nb <- ncol(b)
    va <- rowSums((a-ma)^2)/(na-1)
    vb <- rowSums((b-mb)^2)/(nb-1)
    df <- na+nb-2
    pooled <- (ma-mb)/sqrt((((na-1)*va+(nb-1)*vb)/df)*(1/na+1/nb))
    se2 <- va/na+vb/nb
    unequal <- (ma-mb)/sqrt(se2)
    welch.df <- se2^2 / ((va/na)^2/(na-1)+(vb/nb)^2/(nb-1))
    # Keep zero-variance and infinite statistics as reported by ordinary arithmetic.
    data.frame(gene=rownames(a), difference=ma-mb, pooled_t=pooled,
               pooled_p=2*pt(-abs(pooled),df), separate_t=unequal,
               welch_p=2*pt(-abs(unequal),welch.df), separate_fixed_df_p=2*pt(-abs(unequal),df))
}
make.profile <- function(name, matrix, lines) {
    path <- file.path(out,name)
    if (!dir.create(path)) stop("Cannot create profile ",name)
    take <- meta$cell_line %in% lines
    groups <- meta[take,c("sample","group")]
    x <- matrix[,take,drop=FALSE]
    stopifnot(length(unique(groups$group))==2L)
    tsv(data.frame(gene=rownames(x),x,check.names=FALSE), file.path(path,"expression.tsv"))
    tsv(groups, file.path(path,"groups.tsv"))
    # Read the same serialized numbers that both public commands consume.
    x <- as.matrix(read.delim(file.path(path,"expression.tsv"),row.names=1,check.names=FALSE))
    a <- x[,groups$group=="GLS",drop=FALSE]
    b <- x[,groups$group=="MOS",drop=FALSE]
    fit <- reference(a,b)
    # Verify both formulae against independent scalar implementations in base R.
    finite <- which(is.finite(fit$pooled_t) & is.finite(fit$welch_p))
    check <- finite[unique(round(seq(1,length(finite),length.out=101)))]
    for (i in check) {
        p <- t.test(a[i,],b[i,],var.equal=TRUE)
        u <- t.test(a[i,],b[i,],var.equal=FALSE)
        stopifnot(abs(fit$pooled_t[i]-p$statistic) < 1e-10*max(1,abs(p$statistic)),
                  abs(fit$separate_t[i]-u$statistic) < 1e-10*max(1,abs(u$statistic)),
                  abs(fit$pooled_p[i]-p$p.value) < 1e-12, abs(fit$welch_p[i]-u$p.value) < 1e-12)
    }
    tsv(fit,file.path(path,"reference.tsv"))
    # A single-column signature for downstream enrichment on the defined background.
    keep <- is.finite(fit$pooled_t)
    tsv(data.frame(gene=fit$gene[keep], GLS_minus_MOS=fit$pooled_t[keep]), file.path(path,"pooled-signature.tsv"))
    c(nrow(x),ncol(a),ncol(b),sum(keep),length(check))
}
all.lines <- c("HPAFII","PATU8988S","KP4")
stats <- rbind(cpm=make.profile("cpm", log.cpm, all.lines),
               median_ratio=make.profile("median-ratio",log.ratio.normalized,all.lines),
               hpaf=make.profile("hpaf-vs-kp4",log.cpm,c("HPAFII","KP4")),
               patu=make.profile("patu-vs-kp4",log.cpm,c("PATU8988S","KP4")))
colnames(stats) <- c("genes","GLS","MOS","finite_pooled_t","base_R_checks_per_formula")
tsv(data.frame(profile=rownames(stats),stats), file.path(out,"profiles.tsv"))
print(stats)
