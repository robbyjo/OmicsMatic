# SPDX-License-Identifier: GPL-3.0-or-later
# Run the public-data expressions only. Leave the authors' functions intact.
suppressPackageStartupMessages({
    library(dplyr)
    library(readr)
    library(tidyr)
})
options(readr.show_col_types=FALSE, readr.num_threads=1)
Sys.setenv(VROOM_THREADS=1)
select_steps <- function(file, required) {
    expr <- as.list(parse(file=file))
    labels <- vapply(expr, function(e)
        if (is.call(e) && identical(e[[1]],as.name("<-")) && is.symbol(e[[2]]))
            as.character(e[[2]]) else "", character(1))
    stopifnot(all(vapply(required, function(k) sum(labels == k), integer(1)) == 1))
    expr[labels %in% required]
}
helper <- select_steps("helper_functions.R", c("PP4.loose.threshold", "ibd.regions",
    "uc.regions", "cd.regions", "known.ibd.regions", "map_var_to_region", "read_otar"))
colocs <- select_steps("read_colocs.R", c("otar.ibd.colocs", "plot.otar.top.hits", "otar.hits"))

compare <- function(folder) {
    repo.dir <- paste0(folder,"/")
    for (step in helper) eval(step)
    stopifnot(PP4.loose.threshold == 0.75)
    for (step in colocs) eval(step)
    direct <- otar.ibd.colocs
    direct.top <- plot.otar.top.hits
    direct.genes <- otar.hits
    # Exact duplicate input records exist. Run the same functions a second time with
    # a record number column, then prove that all original values and order survived.
    lines <- readLines(paste0(repo.dir,"data/all_otg_ibd_colocs.txt"),warn=FALSE)
    repo.dir <- paste0(folder,"/tagged/")
    dir.create(paste0(repo.dir,"data"),recursive=TRUE)
    writeLines(paste(lines,c("input_row",seq_len(length(lines)-1)),sep="\t"),
               paste0(repo.dir,"data/all_otg_ibd_colocs.txt"),useBytes=TRUE)
    for (step in colocs) eval(step)
    agree <- function(first, second) {
        stopifnot(identical(names(first),setdiff(names(second),"input_row")))
        for (k in names(first)) stopifnot(identical(first[[k]],second[[k]]))
    }
    agree(direct, otar.ibd.colocs)
    agree(direct.top, plot.otar.top.hits)
    stopifnot(identical(direct.genes,otar.hits))
    # The additional distance / nearest annotations are an independent diagnostic.
    regions <- bind_rows(ibd.regions, uc.regions, cd.regions) %>%
        select(region_file,chr,loci_ID,Signal,Phenotype,start,end,pos)
    annotate <- function(data) {
        data %>% transmute(input_row,study=Study,trait=Trait_reported,lead_variant=Lead_variant,
            ensembl_id=Gene_symbol,symbol=Molecular_trait,tissue=Tissue,source=Source,h4=H4,
            region_file=case_when(grepl("Ulcerative",Trait_reported) ~ "UC",
                                  grepl("Crohn",Trait_reported) ~ "CD",TRUE ~ "IBD"),
            loci_ID,Signal,Phenotype,start=ibd_known_start,end=ibd_known_end,chr,gwas_lead_pos) %>%
            left_join(regions, by=c("region_file","chr","loci_ID","Signal","Phenotype","start","end"),
                      relationship="many-to-one") %>%
            mutate(distance=abs(gwas_lead_pos-pos)) %>%
            select(-chr,-gwas_lead_pos,-pos)
    }
    mapped <- annotate(otar.ibd.colocs) %>%
        group_by(input_row) %>%
        mutate(nearest=tolower(distance == min(distance)), passes=tolower(h4 > PP4.loose.threshold)) %>%
        ungroup()
    stopifnot(!anyNA(mapped))
    write_tsv(mapped,file.path(folder,"mapped.tsv"))
    write_tsv(annotate(plot.otar.top.hits),file.path(folder,"top.tsv"))
    writeLines(otar.hits,file.path(folder,"genes.txt"))
}
for (folder in commandArgs(TRUE)) compare(folder)
writeLines(c(R.version.string, vapply(c("dplyr","readr","tidyr"),
    function(p) paste(p,packageVersion(p)), character(1))),"versions.txt")
