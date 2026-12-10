# Cross-check already published integer bar labels in ED9e with both reported source tables.
args=commandArgs(TRUE)
stopifnot(length(args)==3)
fig5=readxl::read_excel(args[1],sheet="Fig. 5E")
ed9=readxl::read_excel(args[2],sheet="ED 9E")
# Transcribed independently from the eleven printed bars on physical PDF page 35, Extended Data Fig. 9e.
labels=c(TAMs=8084,Neutrophils=7814,undetermined=3811,Fibroblasts=3593,Endothelial_cells=3308,
         Stromal_cells=2725,B_cells=2377,Alveolar_Type_II=1540,Macrophages=1398,Myofibroblasts=482,Secretory_cells=30)
stopifnot(setequal(names(labels),ed9$Cell_Type))
bars=as.numeric(labels[ed9$Cell_Type])
n=round(sum(bars)/sum(ed9$Mean))
stopifnot(n==2931,all(round((ed9$SD/ed9$SE)^2)==n),all(round(ed9$Mean*n)==bars))
reported=tapply(fig5$Count,fig5$Phenotype,sum)
stopifnot(setequal(names(reported),setdiff(names(labels),"undetermined")))
expected=labels[names(reported)];expected["Neutrophils"]=expected["Neutrophils"]+n
stopifnot(all(expected==reported))
out=list(status="PASS",source_pdf_url="https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/PMC12823425.1.pdf",pdf_page=35,
    source_pdf_sha256="a374e5dd25182626c866ad8dfd735d23ed3d744696e20e5cf6754e014ed4fb46",
    printed_ed9e_occurrences=as.list(labels),focal_count_from_printed_totals_and_published_means=n,
    all_11_bar_totals_match_rounded_mean_times_n=TRUE,all_11_sd_se_ratios_support_same_rounded_n=TRUE,
    mean_total_per_focal=sum(ed9$Mean),exact_count_total_per_focal=sum(bars)/n,
    ed9e_neighbor_occurrences=sum(bars),ed9e_undetermined_occurrences=unname(labels["undetermined"]),
    fig5e_assigned_plus_focal=sum(reported),fig5e_by_category=as.list(as.numeric(reported)),
    category_order=names(reported),unchanged_categories=9,neutrophil_occurrences_before_focal_pool=unname(labels["Neutrophils"]),
    neutrophil_occurrences_after_focal_pool=unname(reported["Neutrophils"]),
    check="Across all five hubs, nine non-neutrophil category totals stay identical; neutrophils increase by one per focal cell and the undetermined category is removed.",
    boundary="Aggregate agreement does not identify graph edges, focal cell IDs, tie rules, core membership or reciprocal-edge multiplicity.")
jsonlite::write_json(out,args[3],pretty=TRUE,auto_unbox=TRUE,digits=17)
