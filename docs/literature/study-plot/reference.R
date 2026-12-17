# Run from verify.py in a new temporary directory with checksum-verified inputs.
options(digits=17)
args <- commandArgs(trailingOnly=TRUE)
source_dir <- args[1]
packages <- c("UpSetR","ComplexUpset","ggupset","ggplot2")
versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
writeLines(c(R.version.string,paste(packages,versions)), "runtime.txt")
write_result <- function(x,name) write.table(x,paste0(name,".ref"),row.names=FALSE,quote=FALSE,sep="\t")
read_table <- function(name) read.delim(paste0(name,".tsv"),check.names=FALSE)
# The data and LD are local. No queries to the original position or LD databases.
suppressPackageStartupMessages(library(ggplot2))
for (release in c("1","11")) {
    src <- new.env()
    sys.source(file.path(source_dir,paste0("locus",release,".R")),envir=src)
    a <- src$read_metal(file.path(source_dir,"gwas.tsv"))
    b <- src$read_metal(file.path(source_dir,"eqtl.tsv"))
    paired <- merge(a,b,by="rsid",suffixes=c("1","2"))
    lead <- src$get_lead_snp(paired)
    paired$lead <- as.integer(paired$rsid==lead)
    write_result(paired,paste0("locus",release))
    ld <- read_table("ld")
    fixture <- merge(read_table("left"),read_table("right"),by="id",suffixes=c("1","2"))
    id <- fixture$id
    lead <- id[which.min(fixture$p1+fixture$p2)]
    color <- src$assign_color(id,lead,ld)
    write_result(data.frame(id=id,color=unname(color[id])),paste0("color",release))
}
zscore <- src$read_metal("extreme.tsv",zscore_col="z")
lp <- src$read_metal("logs.tsv",logp_col="logp")
write_result(data.frame(rsid=zscore$rsid,z=zscore$logp,logp=lp$logp),"tails")
# Follow the Figure 5f script on an artificial pair of marker lists.
d <- merge(read_table("left"),read_table("right"),by="id",suffixes=c("1","2"))
d <- d[match(read_table("left")$id,d$id),]
d <- d[!duplicated(d$pos),]
write_result(data.frame(id=d$id,lead=as.integer(d$id==d$id[which.min(d$p1*d$p2)])),"figure")

for (name in c("R030","P013")) {
    d <- read_table(name)[,-1]
    sets <- names(d)
    # UpSetR Counter reports exact, exclusive counts.
    exact <- UpSetR:::Counter(d,length(sets),1,sets,NA,"grey","freq","degree",NULL,NULL,TRUE)
    key <- apply(exact[sets],1,paste0,collapse="")
    counts <- ComplexUpset::upset_data(d, sets, encode_sets=FALSE)$sizes
    labels <- names(counts$exclusive_intersection)
    keys <- vapply(strsplit(labels,"-",fixed=TRUE), function(s)
        paste0(as.integer(sets %in% s),collapse=""),character(1))
    stopifnot(setequal(key,keys),length(key)==length(keys))
    write_result(data.frame(key=keys,count=exact$freq[match(keys,key)],
                  exclusive=unname(counts$exclusive_intersection[labels]),
                  inclusive=unname(counts$inclusive_intersection[labels]),
                  union=unname(counts$inclusive_union[labels])),paste0(name,"_counts"))
}
# Use the authors' raw text file, independently of the Python membership expansion.
# A label contains a non-UTF-8 byte. Extract only the ASCII membership column
# from raw lines. Recoding an entire row can truncate the file on some systems.
path <- file.path(source_dir,"R030_venn_result7408.txt")
raw <- readBin(path, "raw", n=file.size(path))
lines <- strsplit(rawToChar(raw), "\n", fixed=TRUE, useBytes=TRUE)[[1]][-1]
calls <- vapply(strsplit(lines,"\t",fixed=TRUE,useBytes=TRUE), "[", character(1), 2L)
stopifnot(length(calls)==2778,all(grepl("^[A-Za-z ]+$",calls)))
df <- data.frame(Tools=calls)
df$Tools <- as.list(strsplit(df$Tools," "))
p <- ggplot(df,aes(x=Tools)) + geom_bar() + ggupset::scale_x_upset(reverse=TRUE,order_by="degree")
obj <- ggplot_build(p)
scale <- obj$layout$panel_scales_x[[1]]
combos <- strsplit(scale$get_limits(),scale$internal_text_separator,fixed=TRUE)
sets <- names(read_table("R030"))[-1]
keys <- vapply(combos,function(s) paste0(as.integer(sets %in% s),collapse=""),character(1))
bars <- obj$data[[1]]
stopifnot(sum(bars$count)==2778, length(keys)==77)
write_result(data.frame(key=keys,count=bars$count[match(seq_along(keys),bars$x)]),"ggupset")
