# Rebuild the deployed R function fingerprints from the untouched v2.0.1 source.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
needed <- c("qpadm", "qpwave", "qpgraph", "find_graphs", "qpgraph_resample_multi", "compare_fits",
            "f2_from_geno", "f2_from_precomp", "get_f2", "f4blockdat_from_geno",
            "satisfies_numadmix", "parse_qpgraph_graphfile")
hashes <- list()
for (file in sort(list.files(file.path(args[1], "R"), "\\.[Rr]$", full.names = TRUE))) {
    for (expr in parse(file, keep.source = FALSE)) {
        if (!is.call(expr) || length(expr) != 3L || !as.character(expr[[1L]])[1] %in% c("=", "<-") ||
            !is.symbol(expr[[2L]]) || !is.call(expr[[3L]]) ||
            !identical(expr[[3L]][[1L]], as.name("function"))) next
        name <- as.character(expr[[2L]])
        if (!name %in% needed) next
        fun <- eval(expr[[3L]], new.env(parent = baseenv()))
        code <- paste(c(deparse(base::args(fun), width.cutoff = 500L),
                        deparse(body(fun), width.cutoff = 500L)), collapse = "\n")
        hashes[[name]] <- digest::digest(code, algo = "sha256", serialize = FALSE)
    }
}
stopifnot(setequal(names(hashes), needed))
lock <- list(package = "admixtools", version = "2.0.0", tag = "v2.0.1",
             commit = "b9be65b5e62144c94467ac7868b754a6a00b0e68",
             source = "https://github.com/uqrmaie1/admixtools", functions = hashes[sort(needed)])
jsonlite::write_json(lock, args[2], auto_unbox = TRUE, pretty = TRUE)
