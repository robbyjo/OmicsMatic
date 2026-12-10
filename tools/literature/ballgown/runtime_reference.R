# Direct, unwrapped calls on the package authors' 20-sample example.
a <- commandArgs(TRUE)
stopifnot(length(a) == 2L, as.character(packageVersion("ballgown")) == a[1])
suppressPackageStartupMessages(library(ballgown))
options(digits = 17)
out <- a[2]
dir.create(out)
save_table <- function(x, name) {
    write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t",
                row.names = FALSE, quote = FALSE, na = "NA")
}
samples <- rev(sort(list.dirs(system.file("extdata", package = "ballgown"), recursive = FALSE)))
stopifnot(length(samples) == 20L)
i <- seq_along(samples)
labels <- sprintf("Study sample-%02d", i)
pd <- data.frame(id = basename(samples), group = factor(rep(c("control", "case"), 10)),
                 batch = factor(rep(c("A", "A", "B", "B"), 5)),
                 time = i / 3, three = factor(rep(c("one", "two", "three"), length.out = 20)),
                 singleton = factor(c(rep("a", 19), "b")))
pd$group <- relevel(pd$group, ref = "control")
g <- ballgown(samples = samples, pData = pd, verbose = FALSE)
save_table(data.frame(sample = labels, directory = samples), "samples")
p <- data.frame(sample = labels, group = pd$group, batch = pd$batch, time = pd$time,
                three = pd$three, singleton = pd$singleton, check.names = FALSE)
names(p)[3] <- "sequencing batch"
save_table(p[rev(i), ], "phenotypes")
accessors <- list(transcript = c("FPKM", "cov"), gene = "FPKM",
                  exon = c("rcount", "ucount", "mrcount", "cov", "mcov", "cov_sd", "mcov_sd"),
                  intron = c("rcount", "ucount", "mrcount"))
for (feature in names(accessors)) {
    for (measure in accessors[[feature]]) {
        x <- switch(feature, transcript = texpr(g, measure), gene = gexpr(g),
                    exon = eexpr(g, measure), intron = iexpr(g, measure))
        x <- as.matrix(x)
        colnames(x) <- labels
        save_table(data.frame(feature_id = rownames(x), x, check.names = FALSE), paste(feature, measure, sep = "-"))
    }
}
save_table(stattest(g, feature = "transcript", meas = "FPKM", covariate = "group", getFC = TRUE), "category-fc")
save_table(stattest(g, feature = "gene", meas = "FPKM", covariate = "group", adjustvars = "batch",
                   getFC = TRUE), "adjusted-gene")
save_table(stattest(g, feature = "intron", meas = "rcount", covariate = "group", getFC = TRUE,
                   log = FALSE, libadjust = FALSE), "two-group-difference")
save_table(stattest(g, feature = "exon", meas = "mcov", covariate = "time", timecourse = TRUE,
                   df = 3, adjustvars = "batch"), "spline")
save_table(stattest(g, feature = "exon", meas = "ucount", covariate = "three", getFC = TRUE), "three-group")
save_table(stattest(g, feature = "transcript", meas = "cov", covariate = "group",
                   libadjust = FALSE), "no-library-adjustment")
# Directly evaluate the workshop's expression in its historical calling environment.
rowVars <- function(x) apply(as.matrix(x), 1, stats::var)
g_filt <- subset(g, "rowVars(texpr(g)) > 1", genomesubset = TRUE)
stopifnot(nrow(texpr(g_filt)) < nrow(texpr(g)))
for (feature in c("gene", "transcript")) {
    test <- stattest(g_filt, feature = feature, meas = "FPKM", covariate = "group", getFC = TRUE)
    save_table(test, paste0("filtered-", feature))
}
save_table(data.frame(before = nrow(texpr(g)), after = nrow(texpr(g_filt))), "filter-counts")
singular <- tryCatch(stattest(g, feature = "gene", meas = "FPKM", covariate = "singleton"),
                     error = conditionMessage)
stopifnot(is.character(singular), grepl("two replicates", singular, fixed = TRUE))
save_table(data.frame(case = "singleton", original_error = gsub("[\r\n]+", " ", singular)), "direct-failure")
save_table(data.frame(package = c("R", "ballgown", "sva", "limma", "GenomicRanges", "rtracklayer"),
                     version = c(as.character(getRversion()), vapply(c("ballgown", "sva", "limma",
                       "GenomicRanges", "rtracklayer"), function(pkg) as.character(packageVersion(pkg)), ""))),
           "versions")
