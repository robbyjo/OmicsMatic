# Verify the numeric information actually published for the two human lung spatial-neighborhood panels.
args=commandArgs(TRUE)
stopifnot(length(args)==3)
a=readxl::read_excel(args[1],sheet="Fig. 5E")
b=readxl::read_excel(args[2],sheet="ED 9E")
stopifnot(identical(names(a),c("Hub","Phenotype","Count","Total_Cells","Percentage")),
          identical(names(b),c("Cell_Type","Mean","SD","SE","CI_Upper","CI_Lower")))
by_hub=split(a,a$Hub)
summary=lapply(by_hub,function(z){
    stopifnot(nrow(z)==10,length(unique(z$Phenotype))==10,length(unique(z$Total_Cells))==1)
    stopifnot(all(z$Count>=0),all(z$Count==floor(z$Count)),sum(z$Count)==z$Total_Cells[1])
    list(categories=nrow(z),reported_total=z$Total_Cells[1],fractional_percentage_sum=sum(z$Percentage))
})
p_error=max(abs(a$Percentage-100*a$Count/a$Total_Cells))
ci_hi=max(abs(b$Mean+1.96*b$SE-b$CI_Upper));ci_lo=max(abs(b$Mean-1.96*b$SE-b$CI_Lower))
implied_n=(b$SD/b$SE)^2
stopifnot(nrow(a)==50,nrow(b)==11,length(unique(b$Cell_Type))==11,p_error<=0.000001,
          ci_hi<=0.000001,ci_lo<=0.000001,all(round(implied_n)==2931))
out=list(status="PASS",fig5e=list(source_sheet="Fig. 5E",rows=nrow(a),hubs=length(by_hub),
    categories=length(unique(a$Phenotype)),reported_assignments=sum(a$Count),by_hub=summary,
    max_abs_percent_discrepancy=p_error),
    ed9e=list(source_sheet="ED 9E",cell_types=nrow(b),unique_categories=length(unique(b$Cell_Type)),
        two_sided_normal_multiplier=1.96,max_abs_upper_discrepancy=ci_hi,max_abs_lower_discrepancy=ci_lo,
        effective_observations_from_rounded_sd_se_range=as.numeric(range(implied_n)),rounded_common_effective_n=2931,
        note="The effective n is inferred algebraically from rounded SD and SE. The authors did not supply a row-level link to the observed neighborhoods."),
    limits="The source tables contain aggregate counts, percentages and moments; they do not identify the focal cells, member IDs or underlying graph edges.")
jsonlite::write_json(out,args[3],pretty=TRUE,auto_unbox=TRUE,digits=17)
