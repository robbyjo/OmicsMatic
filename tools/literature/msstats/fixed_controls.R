# Source controls for absent conditions and a weighted contrast in a technical dilution study.
# Run with Rscript --vanilla using the private MSstats 4.8.7 library.
suppressPackageStartupMessages(library(MSstats))
stopifnot(as.character(packageVersion("MSstats")) == "4.8.7",
          as.character(packageVersion("MSstatsConvert")) == "1.10.5")
data("DDARawData", package="MSstats")
set.seed(1)
processed <- dataProcess(DDARawData, normalization=FALSE, use_log_file=FALSE, verbose=FALSE)
runs <- processed$ProteinLevelData
# Remove measured groups to exercise the release's issue handling. All retained values,
# run identities and sample labels come from the original unnormalized benchmark.
keep <- !(runs$Protein == "bovine" & runs$GROUP == "C2") &
        !(runs$Protein == "chicken" & runs$GROUP != "C1") &
        !(runs$Protein == "yeast" & runs$GROUP == "C1")
processed$ProteinLevelData <- runs[keep, ]
weights <- rbind(C2_minus_C1=c(-1,1,0,0,0,0), C3_minus_C2=c(0,-1,1,0,0,0),
                 C5_minus_C4=c(0,0,0,-1,1,0), mean_C2_C3_minus_C1=c(-1,.5,.5,0,0,0))
colnames(weights) <- paste0("C",1:6)
fit <- groupComparison(weights, processed, use_log_file=FALSE, verbose=FALSE)
tab <- fit$ComparisonResult
for (col in names(tab)) {
    x <- tab[[col]]
    if (is.numeric(x)) {
        text <- sprintf("%.17g", x)
        text[is.na(x) & !is.nan(x)] <- NA_character_
        tab[[col]] <- text
    }
}
write.table(tab, stdout(), sep="\t", quote=FALSE, row.names=FALSE, na="NA")
