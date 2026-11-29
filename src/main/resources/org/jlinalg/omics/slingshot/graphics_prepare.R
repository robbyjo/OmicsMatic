# Run only while preparing a NEW UNBOUND private runtime. No scientific fit.
args<-commandArgs(TRUE);out<-args[1L];stopifnot(dir.exists(out))
png(file.path(out,"graphics-warmup.png"),width=320,height=320)
plot(c(0,1),c(0,1),xlab="Dim-1",ylab="Dim-2");dev.off()
pdf(file.path(out,"graphics-warmup.pdf"),width=4,height=4)
plot(c(0,1),c(0,1),xlab="Dim-1",ylab="Dim-2");dev.off()
