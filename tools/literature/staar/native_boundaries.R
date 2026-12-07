# Direct STAAR 0.9.6 test for the near-mean fallback, MAC 10/11 and CCT endpoints.
args <- commandArgs(TRUE)
.libPaths(c(args[1],.libPaths()))
stopifnot(as.character(packageVersion("STAAR"))=="0.9.6",!dir.exists(args[2]))
dir.create(args[2]);setwd(args[2]);options(digits=17)
write <- function(x,path) write.table(x,path,quote=FALSE,row.names=FALSE,sep="\t")
id <- c("v1","v2");s <- c(1,1);v <- diag(2);maf <- c(.003,.007);mac <- c(10,11)
w <- cbind(dbeta(maf,1,25),dbeta(maf,1,1));aw <- w^2/dbeta(maf,.5,.5)^2
G <- methods::as(Matrix::Matrix(v,sparse=TRUE),"generalMatrix")
compiled <- STAAR:::STAAR_O_SMMAT(G,v,s,w,w,aw,mac)
stopifnot(STAAR:::Saddle(2,c(1,1))==2,all.equal(as.numeric(compiled[2]),pchisq(2,2,lower.tail=FALSE)))
write(data.frame(variant_id=id,score=s,maf=maf,mac=mac),"scores.tsv")
write(data.frame(variant_id=id,v1=v[,1],v2=v[,2]),"covariance.tsv")
write(data.frame(test=rep(c("SKAT","Burden","ACAT-V"),each=2),beta_weight=rep(c("1,25","1,1"),3),p=as.numeric(compiled)),"expected.tsv")
write(data.frame(p=STAAR::CCT(as.numeric(compiled))),"expected-omnibus.tsv")
stopifnot(STAAR::CCT(c(0,.5))==0,suppressWarnings(STAAR::CCT(c(1,.0001)))==1,
          inherits(try(STAAR::CCT(c(0,1)),silent=TRUE),"try-error"))
