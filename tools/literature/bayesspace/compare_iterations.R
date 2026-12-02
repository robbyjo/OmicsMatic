# Quantify the two documented iteration settings on the shared study patch.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
short <- readRDS(args[1]); long <- readRDS(args[2])
stopifnot(identical(short$spots,long$spots),identical(short$subspots,long$subspots),identical(dimnames(short$y),dimnames(long$y)))
difference <- abs(short$y-long$y)
evidence <- list(spots=length(short$spots),subspots=length(short$subspots),predictions=length(difference),
    spot_adjusted_Rand=mclust::adjustedRandIndex(short$spot_clusters,long$spot_clusters),
    subspot_adjusted_Rand=mclust::adjustedRandIndex(short$sub_cluster,long$sub_cluster),
    median_absolute_prediction_difference=median(difference),max_absolute_prediction_difference=max(difference),
    expression_values_switching_positive=sum((short$y>0)!=(long$y>0)))
jsonlite::write_json(evidence,args[3],auto_unbox=TRUE,digits=16,pretty=TRUE)
