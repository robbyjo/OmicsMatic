# Independent keyed audit against the author-style canonical A/C, A/G reconstruction.
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
root<-normalizePath(args[1]);output<-args[2];setDTthreads(2L)
readgz<-function(path)fread(cmd=paste("gzip -dc",shQuote(path)),showProgress=FALSE)
intake<-file.path(root,"intake")
ld<-readgz(file.path(intake,"ld.tsv.gz")); a<-readgz(file.path(intake,"glg_ldl.tsv.gz"))
setorder(ld,CHR,BP); p<-readgz(file.path(root,"prepared/ldl-cad.tsv.gz"))
comp<-c(A="T",T="A",C="G",G="C")
rows<-list()
for (fmt in c("raw","cause")){
    bname<-if(fmt=="raw")"vanderHarst_cad.tsv.gz" else "vanderHarst_cad-cause.tsv.gz"
    b<-readgz(file.path(intake,bname))
    stopifnot(!anyDuplicated(a$SNP),!anyDuplicated(b$SNP),!anyDuplicated(ld$SNP))
    ia<-match(ld$SNP,a$SNP);ib<-match(ld$SNP,b$SNP)
    aa<-a$A1[ia];ab<-a$A2[ia];ba<-b$A1[ib];bb<-b$A2[ib]
    direction<-integer(nrow(ld));present<-!is.na(ia)&!is.na(ib)
    pos<-present&((aa==ba&ab==bb)|(aa==comp[ba]&ab==comp[bb]))
    neg<-present&((aa==bb&ab==ba)|(aa==comp[bb]&ab==comp[ba]))
    ambiguous<-present & (aa==comp[ab]); direction[pos & !ambiguous]<-1L;direction[neg & !ambiguous]<- -1L
    decisions<-rep("allele_mismatch",nrow(ld))
    decisions[ambiguous]<-"palindromic";decisions[direction!=0]<-"retained"
    decisions[is.na(ib)]<-"missing_trait2";decisions[is.na(ia)]<-"missing_trait1"
    keep<-which(direction!=0);stopifnot(identical(ld$SNP[keep],p$SNP))
    canon<-ifelse(aa[keep] %in% c("A","T"),1,-1)
    for (enc in c("plain","quoted")){
        dir<-file.path(root,"final",paste("harmonize",fmt,enc,sep="-"))
        q<-fread(file.path(dir,"decisions.tsv"));h<-fread(file.path(dir,"aligned.tsv"))
        stopifnot(identical(q$SNP,ld$SNP),identical(q$decision,decisions),identical(q$trait2_sign,direction),
                  identical(h$SNP,p$SNP),identical(h$CHR,p$CHR),identical(h$BP,p$BP),
                  identical(h$A1,aa[keep]),identical(h$A2,ab[keep]))
        err<-c(ld=max(abs(h$L2-p$L2)),input_z1=max(abs(h$Z1-a$Z[ia[keep]])),
               input_z2=max(abs(h$Z2-direction[keep]*b$Z[ib[keep]])),
               canonical_z1=max(abs(canon*h$Z1-p$Z1)),canonical_z2=max(abs(canon*h$Z2-p$Z2)))
        stopifnot(max(err)<1e-10)
        rows[[paste(fmt,enc,sep="-")]]<-list(source_axis=nrow(ld),accepted=nrow(h),
            positive_sign=sum(direction==1),negative_sign=sum(direction== -1),decisions=as.list(table(decisions)),
            max_difference=as.list(err))
    }
}
writeLines(toJSON(list(status="PASS",profiles=rows),pretty=TRUE,auto_unbox=TRUE,digits=16),output)
