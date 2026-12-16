directory <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(as.character(packageVersion("ukbnmr")) == "2.2")
data.table::fwrite(ukbnmr::nmr_info, file.path(directory, "nmr-info.tsv"), sep="\t")
for (name in c("measured", "derived")) {
  x <- data.table::fread(file.path(directory, paste0(name, ".tsv")))
  y <- ukbnmr::compute_extended_ratios(x)
  data.table::fwrite(y, file.path(directory, paste0(name, "-original.tsv")), sep="\t", na="NA")
  print(setdiff(names(y), names(x)))
}
