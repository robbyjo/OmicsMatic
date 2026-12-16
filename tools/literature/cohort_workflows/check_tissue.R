# Controls for human intestinal tissue tables in the pinned PanGIAtlas release.
args <- commandArgs(TRUE)
s <- args[1]
out <- args[2]
for (pkg in c("sp", "MASS")) {
  if (!requireNamespace(pkg, quietly=TRUE)) {
    message("SKIP3. Install the R package ", pkg)
    quit(status=3)
  }
}
stopifnot(packageVersion("sp") == "2.2.4", packageVersion("MASS") == "7.3.65")
stopifnot(dir.create(out))
options(digits=17)
emit <- function(d, name) write.table(d, file.path(out, paste0(name, ".tsv")),
                                      sep="\t", row.names=FALSE, quote=FALSE)
read <- function(name) read.csv(file.path(s, name), check.names=FALSE, fileEncoding="UTF-8",
                                stringsAsFactors=FALSE)
regions <- read("regions.csv")
cells <- read("cells.csv")
stopifnot(nrow(cells)==19671, nrow(regions)==187)
image <- sub(" \\[.*", "", regions$image_name)
pts <- data.frame(image=cells$Image, cell=seq_len(nrow(cells)),
                  x=cells[["Centroid X \u00b5m"]], y=cells[["Centroid Y \u00b5m"]])
emit(pts,"cells")
scale <- 0.4983437248734626
polys <- lapply(seq_along(image), function(i) {
    v <- do.call(rbind, strsplit(strsplit(regions$Points[i], " ")[[1]], ","))
    data.frame(image=image[i], region=i, x=as.numeric(v[,1]), y=as.numeric(v[,2]))
})
emit(do.call(rbind,polys), "polygons")
hits <- lapply(polys, function(poly) {
    idx <- which(pts$image == poly$image[1])
    codes <- sp::point.in.polygon(pts$x[idx],pts$y[idx],poly$x*scale,poly$y*scale)
    data.frame(image=pts$image[idx],region=rep(poly$region[1],length(idx)),
               cell=idx,code=codes)[codes!=0,]
})
emit(do.call(rbind,hits),"hits")
tab <- regions[startsWith(names(regions),"counts_")]
stopifnot(ncol(tab)==5, all(rowSums(tab)==lengths(lapply(hits, function(h) h$cell))))
tab$Tcell_all <- rowSums(tab[,2:4])
g <- factor(ifelse(grepl("control", regions$Text),"Control","MUC6+"),levels=c("Control","MUC6+"))
fits <- lapply(1:7,function(i) {
    d <- data.frame(count=tab[[if(i==7) 2 else i]], group=g, area=regions$area_um2)
    if(i==7) d$image_id <- regions$image_id
    emit(d,paste0("data",i))
    fit <- if(i==7) MASS::glm.nb(count ~ group + log(area) + image_id, data=d) else
                     MASS::glm.nb(count ~ group + log(area), data=d)
    stopifnot(fit$converged, is.null(fit$th.warn), fit$rank==ncol(d))
    b <- summary(fit)$coefficients
    data.frame(model=i, term=rownames(b), beta=b[,1], se=b[,2], z=b[,3], p=b[,4],
               theta=fit$theta, loglik=fit$twologlik/2, row.names=NULL)
})
emit(do.call(rbind,fits),"models")
