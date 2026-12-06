# Run the original MAPS selection, clustering, classification and writers using supplied fitted rows.
# Bind only the regression provider to identity. Every post-fit statement comes from the pinned file.
argv <- commandArgs(TRUE)
caller <- argv[1]
out <- argv[2]
cmd <- parse(file=caller)
env <- new.env(parent=globalenv())
env$commandArgs <- function(trailingOnly=FALSE) c(paste0(out,"/"), "edge.10k", "10000", "1", "None", "pospoisson")
for (expr in cmd) {
  if (is.call(expr) && as.character(expr[[1]])[1] == "for" && identical(expr[[2]], as.name("r"))) {
    env$pospoisson_regression <- function(mm, dataset_length) mm
  }
  eval(expr, env)
}
