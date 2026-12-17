# Run from verify.py in a fresh temporary directory. Never source the downloaded study scripts.
options(digits=17)
folder <- commandArgs(trailingOnly=TRUE)[1]
packages <- c("data.table","dplyr","tidyr","reshape2","matrixStats","readxl","readr")
versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
writeLines(c(R.version.string, paste(packages, versions)), "runtime.txt")
save_table <- function(x, name) {
    write.table(x, paste0(name, ".ref"), row.names=FALSE, quote=TRUE, sep="\t",
                na="NA", qmethod="double", fileEncoding="UTF-8")
}
load_table <- function(name) read.delim(paste0(name, ".tsv"), check.names=FALSE,
                                        colClasses="character", fileEncoding="UTF-8")
book <- file.path(folder, "P153.xlsx")
load_sheet <- function(n, skip) {
    as.data.frame(readxl::read_excel(book, sheet=paste("Table S",n,sep=""), skip=skip,
                                     trim_ws=FALSE, col_types="text", na="NA"))
}
s6 <- load_sheet(6,11)
s7 <- load_sheet(7,5)
stopifnot(nrow(s6)==62, nrow(s7)==1368, !anyDuplicated(s6$cell_type_id))
save_table(s6, "lookup")
save_table(s7, "measurements")
# The article released the long-form result, not the private pre-join table.
wide <- tidyr::pivot_wider(s7, names_from="metric", values_from="value")
stopifnot(nrow(wide)==114, ncol(wide)==14)
metrics <- names(wide)[-(1:2)]
save_table(wide, "metric_wide")
long <- tidyr::pivot_longer(wide, cols=tidyselect::all_of(metrics), names_to="metric", values_to="value")
save_table(long, "metric_long")
save_table(reshape2::melt(as.data.frame(wide), id.vars=c("cell_type","model_name"),
                          measure.vars=metrics, variable.name="metric", value.name="value"), "melt")
save_table(dplyr::left_join(wide, s6, by=c("cell_type"="cell_type_id"),
                            relationship="many-to-one"), "annotated")
save_table(dplyr::anti_join(s6, wide, by=c("cell_type_id"="cell_type")), "unused")
pair <- tidyr::pivot_wider(s7, names_from="model_name", values_from="value")
save_table(pair,"paired")
m <- as.matrix(wide[metrics])
storage.mode(m) <- "double"
p <- as.matrix(pair[setdiff(names(pair),c("cell_type","metric"))])
storage.mode(p) <- "double"
describe <- function(m, labels, rm=FALSE) {
    q <- matrixStats::rowQuantiles(m, probs=c(.25,.75), na.rm=rm, drop=FALSE)
    out <- data.frame(key=labels, n=rowSums(!is.na(m)), missing=rowSums(is.na(m)),
                      mean=matrixStats::rowMeans2(m, na.rm=rm),
                      median=matrixStats::rowMedians(m, na.rm=rm),
                      variance=matrixStats::rowVars(m, na.rm=rm),
                      sd=matrixStats::rowSds(m, na.rm=rm),
                      mad=matrixStats::rowMads(m, na.rm=rm, constant=1.4826),
                      q25=q[,1], q75=q[,2])
    out
}
save_table(describe(t(m),metrics), "by_measure")
save_table(describe(p, pair$metric), "by_pair")

# Published R043 order, with the original lexical representation of all fields retained.
sources <- c("IBD","UC","CD")
regions <- setNames(lapply(sources, function(id) {
    d <- readr::read_tsv(file.path(folder,paste0(id,"_regions.txt")),
                          col_types=readr::cols(.default="c"), trim_ws=FALSE,
                          show_col_types=FALSE, progress=FALSE, num_threads=1)
    save_table(d, id)
    d
}), sources)
save_table(dplyr::bind_rows(regions,.id="region_file"),"all_regions")
save_table(data.table::rbindlist(regions[1:2], use.names=TRUE, idcol="region_file"),"bound")
# The alternation check is a positional operation on two equal-size metric tables.
split_model <- lapply(unique(s7$model_name), function(v) s7[s7$model_name==v,])
stopifnot(length(split_model)==2, identical(split_model[[1]]$metric,split_model[[2]]$metric),
          identical(split_model[[1]]$cell_type,split_model[[2]]$cell_type))
save_table(split_model[[1]],"model1")
save_table(split_model[[2]],"model2")
combined <- data.table::rbindlist(split_model, use.names=TRUE)
save_table(combined[order(rep(seq_len(nrow(split_model[[1]])),2))], "alternate")
# Multiple measures and duplicate-key fixtures exercise R043 and R019 conventions.
freq <- load_table("freq")
save_table(tidyr::pivot_wider(freq, names_from="proportion_class", values_from=c("frequency","n")), "frequency")
serial <- data.table::fread(file="serial.csv", colClasses="character", strip.white=FALSE, na.strings="NA")
save_table(serial, "serial")
save_table(dplyr::rename(serial, chr=chrom, COPY_CHANGE=type), "renamed")
a <- load_table("a")
b <- load_table("b")
for (kind in c("left","right","inner","full","semi","anti")) {
    f <- getExportedValue("dplyr",paste0(kind,"_join"))
    for (policy in c("na","never")) {
        args <- list(x=a, y=b, by=c("group"="group","label"="code"), na_matches=policy)
        if (!kind %in% c("semi","anti")) args$relationship <- "many-to-many"
        save_table(do.call(f,args), paste(kind,policy,sep="_"))
    }
}
z <- load_table("numbers")
x <- as.matrix(z[-1])
storage.mode(x) <- "double"
save_table(describe(x,z$id), "incomplete")
save_table(describe(x,z$id,TRUE), "omit")
w <- load_table("repeated")
w$value <- as.numeric(w$value)
for (k in c("sum","mean","count")) {
    fn <- switch(k, sum=sum, mean=mean, count=length)
    save_table(tidyr::pivot_wider(w, names_from="name", values_from="value", values_fn=fn,
                                  values_fill=-1), paste0("repeated_",k))
}
