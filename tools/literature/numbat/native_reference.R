# Compare Java operations with installed, unmodified numbat and hahmmr functions.
# Run inside an empty private scientific evidence directory.
suppressPackageStartupMessages({library(numbat);library(dplyr);library(data.table)})
stopifnot(as.character(packageVersion("numbat"))=="1.4.2")
dir.create("inputs",showWarnings=FALSE);dir.create("expected",showWarnings=FALSE)
save_table=function(x,path) {
    # Preserve subnormal doubles. data.table::fwrite's default numeric formatter
    # changes an ATC2 amplification prior below .Machine$double.xmin.
    x=as.data.frame(x)
    for (name in names(x)) if (is.double(x[[name]])) x[[name]]=sprintf("%.17g",x[[name]])
    fwrite(x,path,sep="\t",na="NA",quote=FALSE)
}
alleles=as.data.frame(df_allele_example)
save_table(alleles,"inputs/alleles.tsv")
for (mode in c("default","depth")) {
    a=numbat:::get_allele_bulk(alleles, nu=if(mode=="default") 1 else 0,
                              min_depth=if(mode=="default") 0 else 12)
    save_table(a,paste0("expected/bulk-",mode,".tsv"))
}
bulk=numbat:::get_allele_bulk(alleles)
stopifnot(nrow(bulk)>1, all(is.finite(bulk$pAD)),all(is.finite(bulk$p_s)))
# Adjacent SNPs in each chromosome are one independent HMM. Evaluate the same sites
# twice, once at constant imbalance and once at a position-dependent imbalance.
sites=bulk %>% arrange(CHROM,POS) %>% mutate(seg="chr",theta=0.15+0.05*(snp_index%%3))
save_table(sites,"inputs/sites.tsv")
for (mode in c("fixed","variable")) {
    probs=list();fits=list();decoded=list()
    for (s in split(sites,sites$CHROM,drop=TRUE)) {
        theta=if (mode=="fixed") 0.2 else s$theta
        model=numbat:::get_allele_hmm(s$pAD,s$DP,s$p_s,theta,gamma=20)
        p=hahmmr::forward_back_allele(model)[,1]
        probs[[length(probs)+1]]=s %>% transmute(CHROM,seg,POS,snp_id,p_up=p,
            haplo_post=ifelse((p>=0.5)==(GT=="1|0"),"major","minor"))
        fits[[length(fits)+1]]=data.frame(CHROM=s$CHROM[1],seg="chr",sites=nrow(s),
            log_likelihood=hahmmr::likelihood_allele(model),
            neutral_log_likelihood=hahmmr::l_bbinom(s$pAD,s$DP,10,10),
            LLR=numbat:::calc_allele_LLR(s$pAD,s$DP,s$p_s,theta))
        if (mode=="fixed") {
            states=hahmmr::run_allele_hmm_s5(s$pAD,s$DP,s$p_s)
            decoded[[length(decoded)+1]]=s %>% transmute(CHROM,seg,POS,snp_id,state=states)
        }
    }
    save_table(bind_rows(probs),paste0("expected/phase-",mode,".tsv"))
    save_table(bind_rows(fits),paste0("expected/fits-",mode,".tsv"))
    if (mode=="fixed") save_table(bind_rows(decoded),"expected/states.tsv")
}
save_table(select(sites,-theta),"inputs/sites-fixed.tsv")
j=as.data.frame(joint_post_example)
g=c("l11","l20","l10","l21","l31","l22","l00")
prior=c("prior_loh","prior_amp","prior_del","prior_bamp","prior_bdel")
save_table(j[,c("cell","seg",g,prior)],"inputs/combined.tsv")
save_table(j[,c("cell","seg",paste0(g,"_x"),paste0(g,"_y"),prior)],"inputs/paired.tsv")
fit=numbat:::compute_posterior(j)
save_table(fit[,c("cell","seg","Z_amp","Z_loh","Z_del","Z_bamp","Z_bdel","Z_n","Z","Z_cnv",
    "p_amp","p_neu","p_del","p_loh","p_bamp","p_bdel","logBF","p_cnv","p_n","cnv_state_mle","cnv_state_map")],"expected/posterior.tsv")
tree=phylogeny_example
nodes=igraph::as_data_frame(tree,"vertices")
save_table(unique(nodes[,c("clone","GT","compartment")]),"inputs/clones.tsv")
expr=j %>% transmute(cell,seg=as.character(seg),cnv_state,Z_cnv=Z_cnv_x,Z_n=Z_n_x)
allele=j %>% transmute(cell,seg=as.character(seg),cnv_state,Z_cnv=Z_cnv_y,Z_n=Z_n_y)
save_table(expr,"inputs/expression.tsv");save_table(allele,"inputs/allele-post.tsv")
cp=numbat:::get_clone_post(tree,expr,allele)
save_table(cp[,c("cell","clone_opt","GT_opt","p_opt","p_cnv","p_cnv_x","p_cnv_y","compartment_opt")],"expected/cells.tsv")
cl=bind_rows(lapply(sort(unique(nodes$clone)),function(id) data.frame(cell=cp$cell,clone=id,
    p=cp[[paste0("p_",id)]],p_x=cp[[paste0("p_x_",id)]],p_y=cp[[paste0("p_y_",id)]])))
save_table(cl,"expected/clones.tsv")
writeLines(capture.output(sessionInfo()),"sessionInfo.txt")
