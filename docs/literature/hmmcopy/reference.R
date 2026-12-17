# Compare only the aggregation and inference used on prepared human scDNA bins.
args <- commandArgs(TRUE)
source.dir <- args[[1]]
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(plyr))
# New data.table releases disallow implicit melt.data.frame dispatch.
melt <- reshape2::melt
dyn.load(file.path(source.dir, paste0("HMMcopy", .Platform$dynlib.ext)))
source(file.path(source.dir, "bio-segmentation.R"))
defs <- parse(file.path(source.dir, "sc.R"))
for (expr in defs) {
  if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) eval(expr)
}
opt <- list(sample_id = "synthetic")
series <- paste(0:11, collapse = ",")
par <- get_parameters(1000, 0.999999, series, 20, 2.1, "100,100,700,100,25,25,25,25,25,25,25,25",
                      series, 50000, 3, 1)
options(warn = 1)
run_hmmcopy(opt$sample_id, args[[2]], par, args[[3]], "1,2,3,4,5,6")
