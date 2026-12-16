# Evaluate only getManifest from the hash-pinned TCGAbiolinks 2.18.0 source.
args <- commandArgs(trailingOnly=TRUE)
expr <- parse(file=args[1],encoding="UTF-8")
defs <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
               identical(x[[2]],as.name("getManifest")),as.list(expr))
stopifnot(length(defs)==1)
eval(defs[[1]])
hits <- read.delim(args[2],check.names=FALSE,colClasses="character")
manifest <- getManifest(list(results=list(hits)))
write.table(manifest,args[3],row.names=FALSE,quote=FALSE,sep="\t")
