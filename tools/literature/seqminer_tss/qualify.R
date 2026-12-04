# Run from a fresh comparison directory with the three reference files restored as
# refGene_mm9_TSS.bed, fpkm.gz and counts.gz. Supply the executable JAR as argument.
jar <- normalizePath(commandArgs(trailingOnly=TRUE)[1], mustWork=TRUE)
ref <- read.delim("refGene_mm9_TSS.bed", header=FALSE, colClasses="character",
                  col.names=c("chrom","start","end","refseq","gene","strand"))
ref$source_order <- seq_len(nrow(ref))
idsFromTable <- function(path) {
    con <- gzfile(path, "rt")
    on.exit(close(con))
    sub("\t.*$", "", readLines(con)[-1])
}
check <- function(name, ids, mode) {
    src <- paste0(name, ".txt")
    writeLines(ids, src)
    stderr <- paste0(name, ".log")
    code <- system2("java", c("-jar", shQuote(jar), "seqminer-tss", "--reference", "refGene_mm9_TSS.bed",
                             "--ids", src, "--id-type", mode, "--out", name), stdout=stderr, stderr=paste0(name, ".stderr"))
    stopifnot(code == 0L)
    query <- data.frame(input_row=seq_along(ids), query_id=ids)
    expected <- merge(query, ref, by.x="query_id", by.y=if(mode=="gene") "gene" else "refseq", sort=FALSE)
    expected <- expected[order(expected$input_row,expected$source_order), ]
    matched <- unique(expected$input_row)
    raw <- ref[expected$source_order,1:6,drop=FALSE]
    tab <- function(x) if (nrow(x)) do.call(paste, c(unname(as.list(x)), sep="\t")) else character()
    mapping <- cbind(expected[c("input_row","query_id")], raw)
    missing <- query[!query$input_row %in% matched, , drop=FALSE]
    bed <- if(nrow(expected)) with(expected,paste(chrom,start,end,query_id,"0",strand,sep="\t")) else character()
    stopifnot(identical(readLines(file.path(name, "tss.bed")), bed),
              identical(readLines(file.path(name,"mapping.tsv")), c(paste(names(mapping),collapse="\t"), tab(mapping))),
              identical(readLines(file.path(name,"unmatched.tsv")), c("input_row\tquery_id", tab(missing))),
              (nrow(missing)>0) == file.exists(file.path(name,"WARNINGS.md")))
    list(input_rows=length(ids), matched_input_rows=length(matched), unmatched_input_rows=nrow(missing),
         bed_records=length(bed), exact_bed_mapping_and_unmatched=TRUE)
}
results <- list(GSE171127_gene_symbols=check("symbols",idsFromTable("fpkm.gz"),"gene"),
                GSE98124_ensembl_ids=check("ensembl",idsFromTable("counts.gz"),"gene"),
                reference_transcripts=check("transcripts",unique(ref$refseq),"transcript"),
                repeated_and_unknown=check("repeated",c("Pcdh15","absent_id","Pcdh15","pcdh15"),"gene"))
writeLines(c("Pcdh15","Bad\tColumn"),"bad.txt")
status <- system2("java",c("-jar",shQuote(jar),"seqminer-tss","--reference","refGene_mm9_TSS.bed","--ids","bad.txt","--out","bad"),stdout="bad.log",stderr="bad.stderr")
stopifnot(status==2L,!file.exists("bad"))
results$bad_input_exit <- status
results$reference <- list(records=nrow(ref), unique_records=nrow(unique(ref[1:6])),
                          unique_genes=length(unique(ref$gene)), unique_transcripts=length(unique(ref$refseq)),
                          zero_width=sum(ref$start==ref$end))
results$independent_oracle <- R.version.string
jsonlite::write_json(results, "qualification.json", auto_unbox=TRUE, pretty=TRUE)
