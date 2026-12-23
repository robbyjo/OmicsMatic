# SPDX-License-Identifier: GPL-3.0-or-later
# In R, source this file and pass the trusted GenomicSEM result object directly.
export_parallel <- function(fit, directory) {
    S <- fit[["S_Stand"]]
    V <- fit[["V_Stand"]]
    labels <- colnames(S)
    stopifnot(is.matrix(S), is.matrix(V), is.numeric(S), is.numeric(V),
              nrow(S) == ncol(S), nrow(S) >= 3L, nrow(S) <= 24L,
              !is.null(labels), !anyNA(labels), !anyDuplicated(labels),
              all(nzchar(labels)), all(trimws(labels) == labels),
              !any(grepl("[:\t\r\n\"]",labels)), !"trait" %in% labels,
              is.null(rownames(S)) || identical(rownames(S), labels))
    pos <- which(lower.tri(S,diag=TRUE), arr.ind=TRUE)
    pairs <- paste(labels[pos[,1]],labels[pos[,2]],sep=":")
    stopifnot(all(dim(V) == length(pairs)), all(is.finite(S)), all(is.finite(V)))
    # Unlabelled V is positional in the original example. Never overwrite contradictory labels.
    for (keys in dimnames(V)) if (!is.null(keys) && !identical(keys, pairs))
        stop("Check V_Stand trait order and convert labels to row:column before exporting")
    stopifnot(dir.create(directory,recursive=TRUE))
    emit <- function(m, ids, first, path) {
        text <- matrix(sprintf("%.17g",m), nrow=nrow(m))
        writeLines(c(paste(c(first,ids), collapse="\t"),
                     paste(ids,apply(text,1,paste,collapse="\t"),sep="\t")),
                   file.path(directory,path),useBytes=TRUE)
    }
    emit(S, labels, "trait", "S.tsv")
    emit(V, pairs, "pair", "V.tsv")
}
