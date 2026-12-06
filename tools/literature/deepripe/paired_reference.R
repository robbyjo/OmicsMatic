# Independent numerical oracle for one explicitly supplied group of pairs per draw.
args <- commandArgs(trailingOnly = TRUE)
data <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
options(digits = 17)
groups <- split(data, data$draw)
result <- do.call(rbind, lapply(groups, function(rows) {
    delta <- abs(rows$case_alt_score - rows$case_ref_score) -
             abs(rows$control_alt_score - rows$control_ref_score)
    usable <- delta[!is.na(delta) & delta != 0]
    if (!length(usable)) {
        return(data.frame(draw=rows$draw[1], statistic=0, p=NA, nonzero=0))
    }
    result <- wilcox.test(usable, alternative="greater", exact=length(usable)<50L,
                          correct=TRUE, digits.rank=Inf)
    data.frame(draw=rows$draw[1], statistic=unname(result$statistic),
               p=result$p.value, nonzero=length(usable))
}))
write.table(result, file=args[2], sep="\t", row.names=FALSE, quote=FALSE, na="NA")
cat(R.version.string, "\n")
