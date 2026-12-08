# Evaluate an actual sccomp 2.0.0 fit. Run in the native_fit.R output directory.
suppressPackageStartupMessages({library(sccomp);library(dplyr);library(data.table)})
stopifnot(as.character(packageVersion("sccomp"))=="2.0.0")
cmdstanr::set_cmdstan_path(Sys.getenv("CMDSTAN"))
fit=readRDS("fit.rds")
model=attr(fit,"model_input")
# Serialized CmdStan objects can retain absolute paths from the original host.
engine=cmdstanr::as_cmdstan_fit(sort(list.files("cmdstan",pattern="[.]csv$",full.names=TRUE)))
attr(fit,"fit")=engine
write_tsv=function(x,path) {
    x=as.data.frame(x)
    for (nm in names(x)) if (is.double(x[[nm]])) x[[nm]]=sprintf("%.17g",x[[nm]])
    fwrite(x,path,sep="\t",quote=FALSE,na="NA")
}
dir.create("reference",showWarnings=FALSE)
draws=function(kind) {
    f=if(kind=="composition") sccomp:::get_abundance_contrast_draws else sccomp:::get_variability_contrast_draws
    f(fit,NULL) %>% transmute(cell_group,parameter,component=kind,chain=.chain,draw=.draw,value=.value)
}
all_draws=bind_rows(draws("composition"),draws("variability"))
write_tsv(all_draws,"reference/draws.tsv.gz")
comparison=c(stim_minus_ctrl="conditionstim - conditionctrl")
weights=expand.grid(component=c("composition","variability"),parameter=c("conditionstim","conditionctrl"))
weights=transform(weights,contrast="stim_minus_ctrl",weight=ifelse(parameter=="conditionstim",1,-1))
write_tsv(weights,"reference/weights.tsv")
summarise_tests=function(result) {
    extract=function(k,p) {
        data.frame(cell_group=result$cell_group,component=k,parameter=result$parameter,lower=result[[paste0(p,"_lower")]],
           effect=result[[paste0(p,"_effect")]],upper=result[[paste0(p,"_upper")]],pH0=result[[paste0(p,"_pH0")]],
           FDR=result[[paste0(p,"_FDR")]]) %>% filter(!is.na(pH0))
    }
    bind_rows(extract("composition","c"),extract("variability","v"))
}
for (case in c("default","strict","contrast")) {
    result=sccomp_test(fit,contrasts=if(case=="contrast") comparison else NULL,
                       percent_false_positive=if(case=="strict") 10 else 5,
                       test_composition_above_logit_fold_change=if(case=="strict") 0.4 else 0.1)
    tbl=summarise_tests(result)
    if (case=="contrast") {stopifnot(length(unique(tbl$parameter))==1);tbl$parameter="stim_minus_ctrl"}
    write_tsv(tbl,paste0("reference/test-",case,".tsv"))
}
# Use all cell groups and specimens and every retained fit draw. sccomp computes
# log_lik on a column-major M by N matrix; Stan's y is an N by M array.
m=as.data.frame(posterior::as_draws_df(engine$draws(c("beta","precision","log_lik"))),check.names=FALSE)
chain_map=unique(m[,c(".draw",".chain")])
stopifnot(!anyDuplicated(chain_map$.draw),all(all_draws$draw %in% chain_map$.draw))
labeled=all_draws
labeled$chain=chain_map$.chain[match(labeled$draw,chain_map$.draw)]
write_tsv(labeled,"reference/draws-labeled.tsv.gz")
n=model$N;g=model$M;nc=ncol(model$X)
ids=data.frame(sample=rep(rownames(model$y),each=g),cell_group=rep(colnames(model$y),n))
obs=as.numeric(t(model$y));total=rep(model$exposure,each=g)
selected=model$truncation_not_idx
stopifnot(identical(as.integer(selected),seq_len(n*g)))
bn=unlist(lapply(seq_len(g),function(j) sprintf("beta[%d,%d]",seq_len(nc),j)))
pn=unlist(lapply(seq_len(n),function(i) sprintf("precision[%d,%d]",seq_len(g),i)))
ln=sprintf("log_lik[%d]",seq_len(n*g))
stopifnot(all(c(bn,pn,ln) %in% names(m)))
beta=as.matrix(m[,bn]);prec=as.matrix(m[,pn]);stan_lp=as.matrix(m[,ln])
pieces=lapply(seq_len(nrow(m)),function(i) {
    b=matrix(beta[i,],nrow=nc,ncol=g)
    eta=model$X %*% b
    z=exp(eta-apply(eta,1,max));mu=as.numeric(t(z/rowSums(z)));pr=exp(prec[i,])
    a=mu*pr;bb=(1-mu)*pr
    frac=obs/total
    data.frame(ids,chain=m$.chain[i],draw=m$.draw[i],count=obs,exposure=total,proportion=frac,
               mu=mu,precision=pr,stan_log_lik=as.numeric(stan_lp[i,]),
               r_count=lchoose(total,obs)+lbeta(obs+a,total-obs+bb)-lbeta(a,bb),
               r_proportion=dbeta(frac,a,bb,log=TRUE))
})
lik=bind_rows(pieces)
write_tsv(lik,"reference/likelihood.tsv.gz")
write_tsv(data.frame(sample=rownames(model$y),exposure=model$exposure),"reference/sample-totals.tsv")
print(c(groups=g,samples=n,draws=nrow(m),pointwise=nrow(lik),max_difference=max(abs(lik$stan_log_lik-lik$r_count))))
