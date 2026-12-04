# Run with seqminer 9.7 on .libPaths(), indexed/{TTN,MSH6}.vcf.gz and JAR in argv.
library(seqminer)
stopifnot(as.character(packageVersion("seqminer"))=="9.7")
jar <- normalizePath(commandArgs(trailingOnly=TRUE)[1], mustWork=TRUE)
control <- c("##fileformat=VCFv4.2", "##contig=<ID=2,length=200000000>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             '##FORMAT=<ID=DS,Number=1,Type=Float,Description="ALT dosage">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD",
             "2\t10\tfirst\tG\tA\t.\tPASS\t.\tGT:DS\t0/0:2\t1|0:0\t1/1:0\t./.:1",
             "2\t10\tsecond\tG\tT\t.\tPASS\t.\tGT\t1|.\t./0\t1\t0",
             "2\t20\tdel\tATA\tA\t.\tPASS\t.\tGT\t0|1\t.\t0/0\t1/1",
             "2\t30\tmulti\tT\tA,C\t.\tPASS\t.\tGT\t0/2\t1/1\t0/0\t1/2",
             "2\t40\tds\tT\tG\t.\tPASS\t.\tDS\t0.1\t0.4\t0.5\t0.2")
writeLines(control,"control.vcf")
stopifnot(system2("bgzip",c("-c","control.vcf"),stdout="control.vcf.gz")==0L)
stopifnot(system2("tabix",c("-p","vcf","control.vcf.gz"))==0L)
run <- function(name,vcf,lo,hi) {
    system2("java",c("-jar",shQuote(jar),"seqminer2","--vcf",vcf,"--chr","2","--start",lo,"--end",hi,
                     "--hash-input","true","--out",name),stdout=paste0(name,".log"),stderr=paste0(name,".stderr"))
}
check <- function(name,vcf,lo,hi) {
    reg <- sprintf("2:%d-%d",lo,hi)
    m <- readVCFToMatrixByRange(vcf,reg,"")[[1]]
    stopifnot(run(name,vcf,lo,hi)==0L)
    con <- file(file.path(name,"matrix.tsv"),"rt")
    on.exit(close(con))
    stopifnot(identical(readLines(con,1),paste(c("position",colnames(m)),collapse="\t")))
    for(i in seq_len(nrow(m))) {
        stopifnot(identical(readLines(con,1),paste(c(rownames(m)[i],as.integer(m[i,])),collapse="\t")))
    }
    stopifnot(!length(readLines(con,1)))
    v <- read.delim(file.path(name,"variants.tsv"),colClasses="character")
    rows <- system2("tabix",c(vcf,reg),stdout=TRUE)
    fields <- strsplit(rows,"\t",fixed=TRUE)
    stopifnot(nrow(v)==length(fields),identical(v$matrix_row,as.character(seq_along(fields))))
    for(i in seq_along(fields)) {
        f <- fields[[i]]
        stopifnot(identical(unname(unlist(v[i,c("position","id","ref","alt")])),c(paste(f[1],f[2],sep=":"),f[3:5])))
    }
    list(reference=reg,variants=nrow(m),samples=ncol(m),cells=length(m),missing=sum(m== -9),
         exact_positions_sample_order_and_hard_calls=TRUE,exact_alleles=TRUE)
}
result <- list(TTN=check("ttn","indexed/TTN.vcf.gz",179391739L,179669369L),
               MSH6=check("msh6","indexed/MSH6.vcf.gz",48010373L,48033999L),
               single=check("single","indexed/MSH6.vcf.gz",48010386L,48010386L),
               empty=check("empty","indexed/MSH6.vcf.gz",48010370L,48010370L),
               missing_and_repeated=check("repeated","control.vcf.gz",10L,10L),
               deletion=check("deletion","control.vcf.gz",21L,21L))
stopifnot(file.exists("empty/WARNINGS.md"),file.exists("repeated/WARNINGS.md"))
result$controls <- c(multiallelic=run("multi","control.vcf.gz",30,30),
                     dosage_only=run("ds","control.vcf.gz",40,40),
                     missing_index=run("unindexed","control.vcf",1,10))
stopifnot(all(result$controls==c(2L,2L,3L)),!any(file.exists(c("multi","ds","unindexed"))))
result$controls <- as.list(result$controls)
result$runtime <- list(package="seqminer",version=as.character(packageVersion("seqminer")),R=R.version.string)
saveRDS(result,"qualification.rds")
