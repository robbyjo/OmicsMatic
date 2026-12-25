# Base R controls for R046, PanGIAtlas notebook 3_compare_T_cells_R.ipynb.
# Check only the t-test statistics, independently of ggpubr's annotation layer.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla check_gland_density.R regions.csv NEW.tsv")
if (!file.exists(args[1])) {
  message("SKIP3. Restore the published PanGIAtlas regions.csv and retry.")
  quit(status = 3L)
}
if (file.exists(args[2])) stop("Choose a new output path.")
options(digits = 17)
r <- read.csv(args[1], check.names = FALSE, stringsAsFactors = FALSE, encoding = "UTF-8")
excluded <- "RE_IBD_20221220_B18-150-1_B17-31592-1_B18-150-1_B17-31592-1_Scan1.ome.tiff [resolution #1]"
images <- unique(r$image_name)
control <- grepl("control", r$Text, fixed = TRUE)
stopifnot(nrow(r) == 187L, !anyDuplicated(r$roi_id), !anyNA(r$Text), !anyNA(images),
          length(images) == 6L, excluded %in% images, all(table(r$image_name, control) > 0),
          length(r$area_um2) == nrow(r), all(is.finite(r$area_um2)), all(r$area_um2 > 0))

counts <- r[startsWith(names(r), "counts_")]
names(counts) <- sub("^counts_", "", names(counts))
validated <- c("CD3+ CD4+ TCRgd- CD8-", "CD3+ CD8+ TCRgd- CD4-", "CD3+ TCRgd+ CD4- CD8-")
stopifnot(setequal(names(counts), c(validated, "CD3+ CD4- CD8- TCRgd-", "NA")),
          ncol(counts) == 5L, all(is.finite(as.matrix(counts))), all(counts >= 0))
counts$cell_all <- rowSums(counts)
counts$Tcell_all <- rowSums(counts[validated])
density <- counts / r$area_um2

compare <- function(scope, image, paired) {
  keep <- switch(scope, all = rep(TRUE, nrow(r)),
                 by_image = r$image_name == image, excluded = r$image_name != image)
  a <- keep & control
  b <- keep & !control
  do.call(rbind, lapply(names(density), function(marker) {
    value <- density[[marker]]
    x <- value[a]
    y <- value[b]
    if (paired) {
      # Give each image one vote. Match names before computing paired differences.
      x <- tapply(x, r$image_name[a], mean)
      y <- tapply(y, r$image_name[b], mean)
      stopifnot(setequal(names(x), names(y)))
      y <- as.numeric(y[names(x)])
      x <- as.numeric(x)
    }
    small <- min(length(x), length(y)) < 2L
    ans <- data.frame(scope = scope, image = image, phenotype = marker,
                      method = if (paired) "paired" else "welch",
                      n_control = length(x), n_muc6 = length(y),
                      mean_control = mean(x), mean_muc6 = mean(y),
                      difference = if (paired) mean(x - y) else mean(x) - mean(y),
                      se = NA_real_, df = NA_real_, t = NA_real_, p = NA_real_,
                      lower = NA_real_, upper = NA_real_,
                      status = if (small) "skipped" else "ok", stringsAsFactors = FALSE)
    if (!small) {
      test <- t.test(x, y, paired = paired, var.equal = FALSE, conf.level = 0.95)
      if (is.nan(test$p.value)) {
        # R gives zero SE and undefined Welch inference for two all-zero facets.
        stopifnot(!paired, scope == "by_image", all(x == 0), all(y == 0),
                  test$stderr == 0, all(is.nan(c(test$statistic, test$parameter, test$conf.int))))
        ans$status <- "skipped"
        return(ans)
      }
      ans$se <- test$stderr
      ans$df <- unname(test$parameter)
      ans$t <- unname(test$statistic)
      ans$p <- test$p.value
      ans$lower <- test$conf.int[1]
      ans$upper <- test$conf.int[2]
    }
    ans
  }))
}
results <- rbind(compare("all", "ALL", FALSE),
                 do.call(rbind, lapply(images, function(id) compare("by_image", id, FALSE))),
                 compare("excluded", excluded, FALSE),
                 compare("all", "ALL", TRUE),
                 compare("excluded", excluded, TRUE))
skipped <- results$status == "skipped"
singleton <- results$n_control == 1L & results$n_muc6 == 1L
zero <- skipped & !singleton
stopifnot(nrow(results) == 70L, sum(skipped) == 9L, sum(singleton) == 7L,
          all(skipped[singleton]), all(results$scope[skipped] == "by_image"),
          all(results$mean_control[zero] == 0), all(results$mean_muc6[zero] == 0),
          all(is.finite(results$p[!skipped])))
message("Nine within-image tests skipped. Seven have one gland per group and two have all-zero densities.")
write.table(results, args[2], sep = "\t", row.names = FALSE, quote = FALSE)
