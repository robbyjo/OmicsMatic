# Validate published aggregate R012 statistics against independent R implementations.
# Usage: Rscript r012_metafor.R SupplementaryWorkbook.xlsx R-result.json
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
workbook <- args[1]
check <- function(sheet, groups) {
  tab <- as.data.frame(readxl::read_excel(workbook, sheet=sheet, skip=1))
  stopifnot(nrow(tab) > 20)
  wi1 <- tab$msk_fraction / (tab$msk_fraction + tab$fmi_fraction)
  wi2 <- 1 - wi1
  combined <- wi1 * tab$msk_coef + wi2 * tab$fmi_coef
  se <- sqrt((wi1 * tab$msk_se)^2 + (wi2 * tab$fmi_se)^2)
  p <- 2 * pnorm(-abs(combined / se))
  partitions <- do.call(interaction, c(tab[groups], drop=TRUE))
  q <- ave(tab$meta_p, partitions, FUN=function(x) p.adjust(x, method="BH"))
  # Span the original worksheet positions including both ends, without significance-based selection.
  pick <- unique(round(seq.int(1, nrow(tab), length.out=32)))
  errors <- sapply(pick, function(i) {
    fit <- metafor::rma.uni(yi=c(tab$msk_coef[i],tab$fmi_coef[i]),
        sei=c(tab$msk_se[i],tab$fmi_se[i]), weights=c(tab$msk_fraction[i],tab$fmi_fraction[i]),
        method="FE")
    c(beta=abs(as.numeric(coef(fit))-tab$meta_coef[i]), p=abs(fit$pval-tab$meta_p[i]))
  })
  list(published_rows=nrow(tab), base_R_max_abs_effect=max(abs(combined-tab$meta_coef)),
       base_R_max_abs_p=max(abs(p-tab$meta_p)), base_R_max_abs_bh=max(abs(q-tab$meta_FDR)),
       metafor_fixed_effect_fits=length(pick), metafor_max_abs_effect=max(errors[1,]),
       metafor_max_abs_p=max(errors[2,]), adjustment_groups=groups)
}
result <- list(R=as.character(getRversion()), metafor=as.character(packageVersion("metafor")),
               model="Fixed effects, supplied cohort-fraction weights, normal two-sided P",
               alterations=check("Supplementary Table 1", c("ancestry_cancer","alteration_type")),
               burden=check("Supplementary Table 3", "cancer_type"))
stopifnot(result$alterations$metafor_max_abs_effect < 1e-9,
          result$alterations$metafor_max_abs_p < 1e-12,
          result$burden$metafor_max_abs_effect < 1e-4,
          result$burden$metafor_max_abs_p < 1e-4)
jsonlite::write_json(result, args[2], auto_unbox=TRUE, pretty=TRUE, digits=16)
