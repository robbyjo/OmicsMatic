# Direct package check for the synthetic fixture, independent of adapter membership tables.
suppressPackageStartupMessages(library(sf))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
saved <- st_read(args[1],quiet=TRUE)
world <- st_as_sf(maps::map(database="world",plot=FALSE,fill=TRUE),group=TRUE)
targets <- list(North=c("Norway","Sweden","Denmark"),Island="UK",East="China",Pacific="Fiji")
stopifnot(setequal(names(targets),saved$region))
# Compare *planar* coverage on the plotting grid. Units here are square degrees.
errors <- vapply(names(targets),function(name) {
    block <- st_geometry(world[match(targets[[name]],world$ID),])
    block <- st_transform(block,"OGC:CRS84")
    if (name=="Pacific") block <- st_wrap_dateline(block)
    block <- st_set_crs(block,NA)
    if (name=="East" && !st_is_valid(block)) {
        block <- st_make_valid(block)
        if (st_geometry_type(block)=="GEOMETRYCOLLECTION")
            block <- st_collection_extract(block,"POLYGON")
    }
    expected <- st_union(st_combine(block))
    actual <- st_set_crs(st_geometry(saved[saved$region==name,]),NA)
    stopifnot(length(actual)==1,st_is_valid(actual),st_area(expected)>0)
    sum(st_area(st_sym_difference(expected,actual)))/as.numeric(st_area(expected))
},numeric(1))
print(errors)
stopifnot(all(is.finite(errors)),all(errors<1e-8))
