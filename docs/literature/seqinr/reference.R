# SPDX-License-Identifier: GPL-3.0-or-later
# Reference comparison only. Run on selected records, using the original package.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || file.exists(args[2L])) stop("Supply selected FASTA and a new output TSV")
if (!requireNamespace("seqinr", quietly=TRUE) || packageVersion("seqinr") != "4.2.36") {
    message("SKIP3. Restore seqinr 4.2-36 in a private library if allowed or skip the comparison.")
    quit(status=3)
}
options(digits=17)
seqs <- seqinr::read.fasta(args[1L], seqtype="DNA")
ids <- sub("[|].*$", "", names(seqs))
stopifnot(length(ids)>0, !anyDuplicated(ids))
x <- data.frame(transcript=ids, length=seqinr::getLength(seqs),
                gc=vapply(seqs,seqinr::GC,0.0),
                gc_exact=vapply(seqs,seqinr::GC,0.0,exact=TRUE),
                gc1=vapply(seqs,seqinr::GC1,0.0),
                gc2=vapply(seqs,seqinr::GC2,0.0),
                gc3=vapply(seqs,seqinr::GC3,0.0),
                row.names=NULL)
write.table(x,args[2L],sep="\t",quote=FALSE,row.names=FALSE,na="NA")
