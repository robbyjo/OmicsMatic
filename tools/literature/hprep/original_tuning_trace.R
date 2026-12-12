# Observe the original tuning function's completed means through R's trace API.
# Invoke with the same eight trailing command-line arguments consumed by HPRep.R.
# HPREP_SCRIPT is the caller's authorized, unmodified HPRep.R. HPREP_TRACE is a new TSV.
source_path <- Sys.getenv("HPREP_SCRIPT")
trace_path <- Sys.getenv("HPREP_TRACE")
stopifnot(file.exists(source_path), nzchar(trace_path), !file.exists(trace_path))
scope <- new.env(parent = globalenv())
for (expression in parse(source_path)) {
    eval(expression, envir = scope)
    if (is.call(expression) && length(expression) >= 3L && identical(expression[[2L]], as.name("hicrep_tune"))) {
        trace("hicrep_tune", exit = quote({
            evaluated <- seq_len(h + 1L)
            write.table(data.frame(h = evaluated - 1L, mean_score = res[evaluated]),
                        file = Sys.getenv("HPREP_TRACE"), row.names = FALSE, quote = FALSE, sep = "\t")
        }), print = FALSE, where = scope)
    }
    if (is.call(expression) && length(expression) >= 3L && identical(expression[[2L]], as.name("h")) &&
            is.call(expression[[3L]]) && identical(expression[[3L]][[1L]], as.name("hicrep_tune"))) break
}
stopifnot(file.exists(trace_path))
