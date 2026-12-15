args <- commandArgs(trailingOnly=TRUE)
if (!(length(args) %in% c(3,4))) stop("Usage: Rscript check_pracma_areas.R input.tsv calibration output.tsv [packaged-regions.tsv]")
table <- read.delim(args[1], check.names=FALSE, stringsAsFactors=FALSE, colClasses="character")
pixel <- as.numeric(args[2])
stopifnot(is.finite(pixel),pixel>0,"Points" %in% names(table))
areas <- vapply(table$Points, function(vertices) {
  xy <- do.call(rbind,strsplit(strsplit(trimws(vertices),"[[:space:]]+")[[1]],",",fixed=TRUE))
  pracma::polyarea(as.numeric(xy[,1])*pixel, as.numeric(xy[,2])*pixel)
},numeric(1))
table$signed_area_um2 <- sprintf("%.17g", areas)
table$area_um2 <- sprintf("%.17g", abs(areas))
write.table(table, file=args[3], sep="\t", row.names=FALSE, col.names=TRUE, quote=FALSE)
cat("Original pracma ", as.character(packageVersion("pracma")), ", ", length(areas), " polygons, absolute area ", sum(abs(areas)), " square micrometres\n", sep="")

if (length(args) == 4) {
  packaged <- read.delim(args[4], check.names=FALSE, stringsAsFactors=FALSE, colClasses="character")
  if (!identical(names(table),names(packaged)) || nrow(table) != nrow(packaged))
    stop("Packaged columns or polygon count differ")
  measures <- c("signed_area_um2","area_um2")
  for (key in setdiff(names(table),measures))
    if (!identical(table[[key]], packaged[[key]])) stop(paste("Original column differs:",key))
  for (key in measures) {
    delta <- max(abs(as.numeric(table[[key]]) - as.numeric(packaged[[key]])))
    if (!is.finite(delta) || delta > 5e-5) stop(paste("Discrepancy in square micrometres:",key,delta))
    cat(key, " maximum absolute difference ", sprintf("%.17g",delta), "\n", sep="")
  }
}
