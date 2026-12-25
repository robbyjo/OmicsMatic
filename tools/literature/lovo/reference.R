# SPDX-License-Identifier: GPL-3.0-or-later
# Base R control for both omission rules. Optionally audit the published STX4 table.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) || !dir.create(args[1])) stop("Use reference.R NEW_DIRECTORY [STX4.tsv]")
out <- args[1]
options(digits=17, warn=2)
save.table <- function(name, x) {
  for (i in seq_along(x)) if (is.double(x[[i]])) x[[i]] <- sprintf("%.17g",x[[i]])
  write.table(x,file.path(out,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
set.seed(41218)
n <- 2400L
age <- sample(38:77,n,TRUE)
sex <- rbinom(n,1,.48)
batch <- sample(c("North","West","South","East"),n,TRUE)
pc <- matrix(rnorm(n*20),ncol=20,dimnames=list(NULL,paste0("pc",1:20)))
genotypes <- matrix(rbinom(n*12,1,.065),ncol=12,dimnames=list(NULL,paste0("v",1:12)))
genotypes[1:12,1:2] <- 1L
genotypes[,12] <- 0L
z <- rowSums(genotypes[,1:5])>0
samples <- data.frame(sample=paste0("s",seq_len(n)),age=age,age2=age^2,sex=sex,age_sex=age*sex,batch=batch,pc,
  BMI=24+.031*age+.9*z+sex+rnorm(n,sd=4)+.6*pc[,2],
  T2D=rbinom(n,1,plogis(-2.9+.022*age+.4*z+.1*sex+.15*pc[,4])))
samples$BMI[c(3,8,28)] <- NA
samples$T2D[c(2,8)] <- NA
samples$pc8[c(21,24)] <- NA
samples$batch[10] <- NA
masks <- data.frame(gene=c(rep("A",10),rep("B",5)),
                    mask=rep(c("broad","narrow","group"),c(6,4,5)),
                    variant=paste0("v",c(1:5,12,1:4,6:10)))
w <- which(genotypes[,1:10]==1,arr.ind=TRUE)
calls <- data.frame(sample=samples$sample[w[,1]],variant=colnames(genotypes)[w[,2]])
save.table("samples",samples)
save.table("masks",masks)
save.table("carriers",calls[sample(nrow(calls)),])
covars <- c("age","age2","sex","age_sex",colnames(pc))
for (trait in c("BMI","T2D")) for (rule in c("recode","exclude")) {
  selected <- complete.cases(samples[,c(trait,covars,"batch")])
  results <- list()
  for (key in unique(masks$mask)) {
    variants <- masks$variant[masks$mask==key]
    original <- rowSums(genotypes[,variants,drop=FALSE])>0
    for (omit in c("ALL",variants)) {
      member <- if (omit=="ALL") rep(FALSE,n) else genotypes[,omit]>0
      carrier <- rowSums(genotypes[,setdiff(variants,omit),drop=FALSE])>0
      keep <- selected & !(rule=="exclude" & member)
      dat <- data.frame(samples[keep,],carrier=as.numeric(carrier[keep]))
      model <- glm(reformulate(c("carrier",covars,"batch"),trait),data=dat,
                   family=if (trait=="BMI") gaussian() else binomial())
      stopifnot(model$converged, model$rank==29L)
      b <- summary(model)$coefficients["carrier",]
      if (omit=="ALL") baseline <- b[1]
      results[[length(results)+1L]] <- data.frame(gene=masks$gene[match(key,masks$mask)],
        mask=key,variant_excluded=omit,n=nrow(dat),carriers=sum(dat$carrier),
        lost_carriers=sum(selected & original)-sum(dat$carrier),beta=b[1],se=b[2],statistic=b[3],
        p=b[4],log_p=log(b[4]),df=if (trait=="BMI") model$df.residual else NA_integer_,
        cases=if (trait=="T2D") sum(dat$T2D) else NA_integer_,
        carrier_cases=if (trait=="T2D") sum(dat$carrier*dat$T2D) else NA_integer_,
        variant_carriers=sum(member & selected),overlapping_carriers=sum(selected & member & carrier),
        delta_beta=b[1]-baseline)
    }
  }
  save.table(paste0(trait,"-",rule),do.call(rbind,results))
}
if (length(args)>1L) {
  a <- read.delim(args[2],check.names=FALSE,na.strings=NULL)
  stopifnot(nrow(a)==2178L,identical(names(a),c("Pheno","GENE","MASK","variant_excluded",
           "N_carriers","BETA/LOG_OR","SE","T/Z","P")), !anyDuplicated(a[,1:4]),
           all(a$Pheno %in% c("BMI","T2D")),all(a$P>0 & a$P<=1),all(a$SE>0))
  key <- paste(a$Pheno,a$GENE,a$MASK)
  full <- which(a$variant_excluded=="NA")
  f <- full[match(key,key[full])]
  lost <- a$N_carriers[f]-a$N_carriers
  stopifnot(length(full)==27L,!anyDuplicated(key[full]),all(lost>=0),
            all(tapply(lost,key,sum)==tapply(a$N_carriers[f],key,max)))
  bmi <- a$Pheno=="BMI"
  stat <- a[["T/Z"]]
  # Infer the BMI degrees of freedom independently for every published t / P pair.
  implied <- vapply(which(bmi),function(i) uniroot(function(df)
    pt(-abs(stat[i]),df,log.p=TRUE)+log(2)-log(a$P[i]),c(1000,1e7),tol=1e-5)$root,0)
  base <- unique(round(implied[a$variant_excluded[bmi]=="NA"]))
  stopifnot(length(base)==1L,all(round(implied)+lost[bmi]==base))
  lp <- log(2)+pnorm(-abs(stat),log.p=TRUE)
  fixed <- lp
  lp[bmi] <- log(2)+pt(-abs(stat[bmi]),base-lost[bmi],log.p=TRUE)
  fixed[bmi] <- log(2)+pt(-abs(stat[bmi]),base,log.p=TRUE)
  statistic_error <- abs(a[["BETA/LOG_OR"]]/a$SE-stat)
  stopifnot(max(statistic_error)<1e-12,max(abs(lp-log(a$P)))<1e-10)
  save.table("stx4-check",data.frame(trait=a$Pheno,gene=a$GENE,mask=a$MASK,omitted=a$variant_excluded,
    carriers=a$N_carriers,lost=lost,statistic_error=statistic_error,log_p_error=abs(lp-log(a$P)),
    fixed_df_log_p_error=abs(fixed-log(a$P)),df=ifelse(bmi,base-lost,NA_integer_),
    delta_beta=a[["BETA/LOG_OR"]]-a[["BETA/LOG_OR"]][f],probability=a$P))
}
cat("Checked with",R.version.string,"\n")
