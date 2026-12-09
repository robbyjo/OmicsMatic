# Descriptive sensitivity of the released untreated-cell-line contrast.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript contrast_sensitivity.R NORMALIZED NEW_JSON")
if (file.exists(args[2])) stop("Select a new output file")
read.tsv <- function(path) read.delim(path, check.names=FALSE, colClasses=c(gene="character"))
names.profiles <- c("cpm","median-ratio","hpaf-vs-kp4","patu-vs-kp4")
read.fit <- function(name) read.tsv(file.path(args[1],name,"reference.tsv"))
fits <- setNames(lapply(names.profiles, read.fit),names.profiles)
adjusted <- function(p) {
    out <- rep(NA_real_,length(p))
    take <- is.finite(p)
    out[take] <- p.adjust(p[take],method="BH")
    out
}
top <- function(fit, column, high) {
    x <- fit[[column]]
    ok <- which(is.finite(x))
    # Resolve tied ranks at a cutoff by numeric Entrez ID.
    fit$gene[ok[head(order(if (high) -x[ok] else x[ok],as.numeric(fit$gene[ok])),50)]]
}
summarize <- function(fit) {
    keep <- is.finite(fit$pooled_t) & is.finite(fit$separate_t)
    list(genes=nrow(fit), finite_both=sum(keep), undefined_both=sum(is.nan(fit$pooled_t) & is.nan(fit$separate_t)),
         BH_below_0_05_pooled=sum(adjusted(fit$pooled_p) < 0.05,na.rm=TRUE),
         BH_below_0_05_Welch=sum(adjusted(fit$welch_p) < 0.05,na.rm=TRUE),
         BH_decisions_differ=sum((adjusted(fit$pooled_p) < 0.05)!=(adjusted(fit$welch_p) < 0.05),na.rm=TRUE),
         pooled_Welch_spearman=cor(fit$pooled_t[keep],fit$separate_t[keep],method="spearman"),
         shared_top50_up=length(intersect(top(fit,"pooled_t",TRUE),top(fit,"separate_t",TRUE))),
         shared_top50_down=length(intersect(top(fit,"pooled_t",FALSE),top(fit,"separate_t",FALSE))))
}
compare <- function(a, b) {
    stopifnot(identical(a$gene,b$gene))
    ok <- is.finite(a$pooled_t) & is.finite(b$pooled_t)
    list(finite_in_both=sum(ok), same_nonzero_direction=sum(a$pooled_t[ok]*b$pooled_t[ok]>0),
         opposite_direction=sum(a$pooled_t[ok]*b$pooled_t[ok]<0),
         spearman=cor(a$pooled_t[ok],b$pooled_t[ok],method="spearman"),
         shared_top50_up=length(intersect(top(a,"pooled_t",TRUE),top(b,"pooled_t",TRUE))),
         shared_top50_down=length(intersect(top(a,"pooled_t",FALSE),top(b,"pooled_t",FALSE))))
}
save <- list(profiles=lapply(fits,summarize), normalization=compare(fits[["cpm"]],fits[["median-ratio"]]),
             separate_cell_lines=compare(fits[["hpaf-vs-kp4"]],fits[["patu-vs-kp4"]]),
             multiple_testing="Benjamini-Hochberg adjustment within each profile over finite p-values.",
             independent_units="Three distinct cell lines. Replicates are retained within each line.")
jsonlite::write_json(save,args[2],auto_unbox=TRUE,pretty=TRUE,digits=16)
