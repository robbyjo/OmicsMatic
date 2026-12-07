# Export the historical EWCE default (human/human HomoloGene) used for this background sensitivity.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=3L) stop("Usage: Rscript study_background.R RLIB new_gene_list.txt new_metadata.json")
.libPaths(c(normalizePath(args[1]),.libPaths()))
x <- unique(orthogene::create_background("human","human",output_species="human",method="homologene"))
if (length(x)!=19129 || anyNA(x) || anyDuplicated(x)) stop("Unexpected package background")
writeLines(x,args[2])
jsonlite::write_json(list(species="Homo sapiens",taxon_id=9606,source="orthogene::create_background",
    method="homologene",genes=length(x),R=R.version.string,EWCE=as.character(packageVersion("EWCE")),
    orthogene=as.character(packageVersion("orthogene")),homologene=as.character(packageVersion("homologene"))),
    args[3],pretty=TRUE,auto_unbox=TRUE)
