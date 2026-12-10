# Run the installed RANN release on every case declared by native_qualify.py.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L, as.character(packageVersion("RANN")) == args[1])
cases <- read.delim(args[2], colClasses = "character", check.names = FALSE)
dir.create(args[4], recursive = TRUE, showWarnings = FALSE)
input <- function(name) {
    tab <- read.delim(file.path(args[3], paste0(name, ".tsv")), check.names = FALSE)
    as.matrix(tab[, -1, drop = FALSE])
}
for (i in seq_len(nrow(cases))) {
    x <- cases[i, ]
    opts <- list(data = input(x$data), k = as.integer(x$k), treetype = x$tree,
                 searchtype = x$search, eps = as.numeric(x$eps), radius = as.numeric(x$radius))
    if (x$query != "SELF") opts$query <- input(x$query)
    result <- do.call(RANN::nn2, opts)
    path <- file.path(args[4], paste0(x$name, ".tsv"))
    rows <- sprintf("%d\t%.17g", as.integer(t(result$nn.idx)), as.vector(t(result$nn.dists)))
    writeLines(rows, path)
}
