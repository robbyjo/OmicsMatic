# Public per-gene external-validation summaries for the coTWAS INGENE model.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a) == 1L)
suppressPackageStartupMessages(library(jsonlite))
regions <- c("AMY", "CN", "dACC", "DLPFC", "HP", "sACC")
fn <- function(name) file.path(a, name)
sets <- readRDS(fn("INGENE_crossdatasets_replicable_by_region.Rds"))
summary <- list()
for (region in regions) {
    e <- new.env()
    file <- paste0("INGENE_", region, "_performance_in_GTEx.RData")
    n <- load(fn(file), envir=e)
    stopifnot(length(n)==1L)
    data <- e[[n]]
    stopifnot(all(c("gene","r_square_adjusted","r_squared","cor","region","val_dataset") %in% names(data)))
    for (col in c("r_square_adjusted","r_squared","cor")) {
        raw <- data[[col]]
        data[[col]] <- as.numeric(as.character(raw))
        stopifnot(all(is.na(raw) | is.finite(data[[col]])))
    }
    list_values <- sets[[unique(as.character(data$region))]]
    xy <- list_values$GTEx_LIBD
    yz <- list_values$LIBD_CMC
    stopifnot(length(xy)==list_values$GTEx_LIBD_count, length(yz)==list_values$LIBD_CMC_count)
    summary[[region]] <- list(GTEx_LIBD_roster=length(unique(xy)), LIBD_CMC_roster=length(unique(yz)),
       intersection_both_rosters=length(intersect(xy,yz)), union_both_rosters=length(union(xy,yz)),
       listed_ALL=length(unique(list_values$ALL)), GTEx_table_and_roster=length(intersect(data$gene,xy)),
       GTEx_table_and_LIBD_CMC_roster=length(intersect(data$gene,yz)),rows=nrow(data), unique_genes=length(unique(data$gene)),
       validation_labels=sort(unique(as.character(data$val_dataset))),
       region_labels=sort(unique(as.character(data$region))),
       with_adjusted_r2=sum(is.finite(data$r_square_adjusted)),
       mean_adjusted_R2=mean(data$r_square_adjusted,na.rm=TRUE),
       median_adjusted_R2=median(data$r_square_adjusted,na.rm=TRUE),
       mean_R2=mean(data$r_squared,na.rm=TRUE),
       finite_pearson_r=sum(is.finite(data$cor)),
       positive_pearson_r=sum(data$cor > 0,na.rm=TRUE))
}
cat(toJSON(list(scope="Released per-gene INGENE external-validation summaries",
                regions=summary,crossdataset_member_names=names(sets)),
          digits=16, auto_unbox=TRUE, pretty=TRUE), "\n")
