# Construct a checked public-example preactivation state and original behavior controls.
args<-commandArgs(TRUE)
if(length(args)!=1L)stop("Usage: original_boundaries.R NEW_DIRECTORY")
out<-args[1];if(dir.exists(out))stop("Output exists");dir.create(out,recursive=TRUE)
library(hdp)
data(mut_count)
state<-hdp_init(c(0,rep(1,3),rep(2:4,each=100)),c(1,rep(2,3),rep(3:5,each=100)),rep(1,96),rep(1,5),rep(1,5))
state<-hdp_setdata(state,5:304,as.data.frame(mut_count,check.names=FALSE))
stopifnot(all(rowSums(mut_count)==vapply(dp(state)[5:304],numdata,integer(1))))
saveRDS(state,file.path(out,"real-heldout.rds"))
# Two sources with the same topology and category dimensions can have different observations.
data(mut_example_multi)
bad<-chains(mut_example_multi)[1:2]
alter<-final_hdpState(bad[[2]])
index<-which(vapply(dp(alter),numdata,integer(1))>0)[1]
old<-alter@dp[[index]]@datass[1]
alter@dp[[index]]@datass[1]<-if(old==1L) 2L else 1L
bad[[2]]@hdp<-alter
saveRDS(bad,file.path(out,"mismatched.rds"))

xtab<-data.frame(X=c(2L,0L,1L,1L),Y=c(0L,2L,1L,0L),Z=c(0L,0L,0L,1L))
names<-c("leafA","leafB","leafC","leafD")
simple<-hdp_init(c(0L,rep(1L,4L)),c(1L,rep(2L,4L)),rep(1,3),c(1,1),c(1,1))
broken<-hdp_setdata(simple,2:5,xtab)
observed<-vapply(dp(broken)[2:5],numdata,integer(1))
stopifnot(identical(unname(observed),rep(1L,4L)),all(rowSums(xtab)==2L))
write_tsv<-function(x,name)write.table(x,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
write_tsv(data.frame(sample=names,xtab),"equal-counts.tsv")
write_tsv(data.frame(node=c("root",names),parent=c(".",rep("root",4)),cp=c(1,rep(2,4))),"equal-nodes.tsv")
write_tsv(data.frame(chain=c("a","b"),activation_seed=c(73,74),sampling_seed=c(83,84)),"equal-chains.tsv")
write_tsv(data.frame(input_rows=nrow(xtab),intended_items=sum(xtab),literal_original_items=sum(observed)),
          "original-equal-outcome.tsv")
