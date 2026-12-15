# Independent R007 control with the author model and lmerTest denominator degrees of freedom.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
if (!requireNamespace("lmerTest", quietly = TRUE) || !requireNamespace("lme4", quietly = TRUE))
    stop("Install lme4 1.1-35.5 and lmerTest before running the R007 control.")
d <- read.delim(args[1], stringsAsFactors = FALSE)
d$cell_type <- factor(d$cell_type, levels = c("Basal", "Luminal"))
d$genotype <- factor(d$genotype, levels = c("BRCA1", "BRCA2", "WT"))
fit <- lmerTest::lmer(percentage_aneuploidy ~ age + cell_type + genotype + (1 | sample), d, REML = TRUE)
m <- coef(summary(fit, ddf = "Satterthwaite"))
stopifnot(nobs(fit) == 38L, df.residual(fit) == 31L, nrow(m) == 5L)
options(digits=17)
save_table <- function(table, filename) {
    write.table(table, file.path(args[2], filename), row.names = FALSE, sep = "\t", quote = FALSE)
}
fixed <- data.frame(term=rownames(m), estimate=m[,1], std_error=m[,2], statistic=m[,4], df=m[,3], p_value=m[,5])
save_table(fixed, "fixed-effects.tsv")
for (file in c("ci.tsv", "satterthwaite-ci.tsv")) {
    df <- if (file == "ci.tsv") rep(df.residual(fit),nrow(m)) else m[,3]
    q <- qt(0.975, df)
    save_table(data.frame(term=rownames(m), df=df, lower=m[,1]-q*m[,2], upper=m[,1]+q*m[,2]), file)
}
save_table(data.frame(R=as.character(getRversion()), lme4=as.character(packageVersion("lme4")),
                      lmerTest=as.character(packageVersion("lmerTest")), Matrix=as.character(packageVersion("Matrix"))),
           "versions.tsv")
