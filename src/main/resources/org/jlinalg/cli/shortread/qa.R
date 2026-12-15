# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
if (args[1] != "-") .libPaths(c(args[1], .libPaths()))
diagnose <- function(message, code) {
    writeLines(message, "diagnostic.txt")
    message(message)
    quit(save="no", status=code)
}
needed <- c("ShortRead", "BiocParallel", "jsonlite")
for (pkg in needed) {
    if (!requireNamespace(pkg, quietly=TRUE))
        diagnose(paste("Install the R package", pkg, "in the selected library and retry"), 3L)
}

run <- function() {
    input <- args[2]
    sampled <- identical(args[3], "sampled")
    bp <- if (args[5] != "-") BiocParallel::SerialParam(RNGseed=as.integer(args[5])) else BiocParallel::SerialParam()
    call <- list(dirPath=input, type="fastq", sample=sampled, BPPARAM=bp)
    if (sampled) call$n <- as.integer(args[4])
    qa <- do.call(ShortRead::qa, call)
    dest <- "results"
    dir.create(dest)
    export <- function(tbl, name, lane=FALSE) {
        if (lane) tbl <- data.frame(lane=rownames(tbl), tbl, check.names=FALSE)
        write.table(tbl, file.path(dest, paste0(name, ".tsv")), sep="\t", row.names=FALSE,
                    quote=FALSE, na="NA", fileEncoding="UTF-8")
    }
    export(qa[["readCounts"]], "read-counts", TRUE)
    export(qa[["baseCalls"]], "base-calls", TRUE)
    export(qa[["readQualityScore"]], "read-quality-score")
    export(qa[["baseQuality"]], "base-quality")
    export(qa[["alignQuality"]], "align-quality")
    export(qa[["frequentSequences"]], "frequent-sequences")
    export(qa[["sequenceDistribution"]], "sequence-distribution")
    export(qa[["perCycle"]]$baseCall, "per-cycle-base-calls")
    export(qa[["perCycle"]]$quality, "per-cycle-quality")
    export(qa[["perTile"]]$readCounts, "per-tile-read-counts")
    export(qa[["perTile"]]$medianReadQualityScore, "per-tile-quality")
    export(qa[["adapterContamination"]], "adapter-contamination", TRUE)
    saveRDS(qa, file.path(dest, "qa.rds"))
    ShortRead::report(qa, dest=file.path(dest, "report"), type="html")
    analyzed <- sum(as.numeric(qa[["sequenceDistribution"]]$nOccurrences) * qa[["sequenceDistribution"]]$nReads)
    list(ShortRead=as.character(utils::packageVersion("ShortRead")),
         BiocParallel=as.character(utils::packageVersion("BiocParallel")), R=R.version.string,
         mode=args[3], sample_size=if (sampled) as.integer(args[4]) else NULL,
         seed=if (args[5] != "-") as.integer(args[5]) else NULL,
         reads=as.numeric(qa[["readCounts"]]$read), reads_analyzed=as.numeric(analyzed))
}
tryCatch({
    notes <- character()
    record <- withCallingHandlers(run(), warning=function(w) {
        notes <<- unique(c(notes, conditionMessage(w)))
    })
    record$warnings <- as.list(notes)
    jsonlite::write_json(record, "results/runtime.json", auto_unbox=TRUE, null="null", digits=NA)
}, error=function(e) diagnose(conditionMessage(e), 2L))
