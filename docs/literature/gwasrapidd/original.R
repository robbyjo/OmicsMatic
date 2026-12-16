args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
suppressPackageStartupMessages(library(gwasrapidd))
stopifnot(packageVersion("gwasrapidd") == "0.99.14")
source <- args[1]
rows <- lapply(c("rs3798440","rs7329174","rs7904579"), function(rs) {
    page <- jsonlite::fromJSON(file.path(source, rs, "associations.json"))
    obj <- list(content=gwasrapidd:::missing_to_na(page),status="OK")
    parsed <- gwasrapidd:::a_obj_to_associations(gwasrapidd:::peel_off_embedded(obj))
    tab <- parsed@associations
    data.frame(variant_id=rs,tab,check.names=FALSE)
})
write.table(do.call(rbind,rows),args[2],sep="\t",row.names=FALSE,na="NA",quote=FALSE)
