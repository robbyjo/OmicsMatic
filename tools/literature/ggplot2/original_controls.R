# Source-built controls for original ggplot2. The packaged bridge is not used here.
args <- commandArgs(TRUE)
mode <- args[1]; d <- normalizePath(args[2])
options(digits=17)
read <- function(file) read.delim(file.path(d,file),check.names=FALSE)
write <- function(data,file) write.table(data,file.path(d,file),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
if (mode=="prepare") {
  archive <- normalizePath(args[3])
  member <- "survival/data/cancer.rda"
  extracted <- tempfile();dir.create(extracted)
  utils::untar(archive,files=member,exdir=extracted)
  e <- new.env();load(file.path(extracted,member),envir=e)
  if (requireNamespace("survival",quietly=TRUE) && as.character(packageVersion("survival"))=="3.8.6")
    stopifnot(identical(e$mgus2,survival::mgus2))
  frame <- e$mgus2[,c("age","sex","dxyr","hgb","creat","mspike")]
  stopifnot(nrow(frame)==1384,sum(is.na(frame$hgb))==13)
  write(frame,"clinical.tsv")
  offset <- transform(frame,n=dxyr-1980L)
  stopifnot(any(offset$n < -1),any(offset$n == -1),any(offset$n == 0),any(offset$n > 0))
  write(offset,"offset.tsv")
  frame$decade <- floor(frame$age/10)*10
  avg <- aggregate(hgb~decade+sex,frame,mean)
  write(avg,"averages.tsv")
  quant <- aggregate(cbind(age,hgb)~sex,frame,function(x) quantile(x,c(.25,.5,.75),names=FALSE))
  pts <- data.frame(sex=quant$sex,age=quant$age[,2],hgb=quant$hgb[,2],alo=quant$age[,1],ahi=quant$age[,3],
                    hlo=quant$hgb[,1],hhi=quant$hgb[,3])
  write(pts,"ranges.tsv")
  quit(save="no")
}
suppressPackageStartupMessages(library(ggplot2))
clinical <- read("clinical.tsv"); avg <- read("averages.tsv"); pt <- read("ranges.tsv")
case <- args[3]
p <- switch(case,
  log1p_domain = ggplot(read("offset.tsv"),aes(n,hgb)) + geom_point() + scale_x_continuous(trans="log1p"),
  secondary = {
    clinical$dxyr <- factor(clinical$dxyr)
    ggplot(clinical,aes(sex,fill=dxyr)) + geom_bar(position="fill") +
      scale_y_continuous(sec.axis=sec_axis(~ . * 1500,name="Cells",breaks=seq(0,1500,300)))
  },
  box = ggplot(clinical,aes(sex,hgb,fill=sex))+geom_boxplot()+facet_wrap(vars(sex)),
  point_log = ggplot(clinical,aes(creat,hgb,colour=sex))+geom_point()+scale_x_log10(limits=c(.4,4)),
  line = ggplot(avg,aes(decade,hgb,colour=sex,group=sex))+geom_line(),
  step = ggplot(avg,aes(decade,hgb,colour=sex,group=sex))+geom_step(),
  tile = ggplot(avg,aes(decade,sex,fill=hgb))+geom_tile(colour="#FFFFFF")+scale_fill_gradient(low="#FFFFFF",high="#447241",space="Lab"),
  col = ggplot(avg,aes(decade,hgb,fill=sex))+geom_col(position="stack"),
  violin = ggplot(clinical,aes(sex,hgb,fill=sex))+geom_violin(),
  density = ggplot(clinical,aes(hgb,colour=sex))+geom_density(),
  density2d = ggplot(clinical,aes(creat,hgb))+geom_density_2d(),
  smooth_lm = ggplot(clinical,aes(age,hgb,colour=sex))+geom_smooth(method="lm",formula=y~x),
  smooth_loess = ggplot(clinical,aes(age,hgb,colour=sex))+geom_smooth(method="loess",formula=y~x),
  bars_points = {
    clinical$sex <- factor(clinical$sex,levels=c("M","F"))
    avg$sex <- factor(avg$sex,levels=c("M","F"))
    ggplot()+geom_bar(data=clinical,aes(sex,fill=factor(dxyr)),position="fill")+
      geom_point(data=avg,aes(sex,hgb))+labs(x="sex",y="hgb",fill="dxyr")
  },
  intervals = ggplot(pt,aes(age,hgb,colour=sex))+geom_point()+
    geom_segment(aes(x=alo,xend=ahi,yend=hgb))+geom_segment(aes(xend=age,y=hlo,yend=hhi)),
  palette = {
    avg$sex <- factor(avg$sex,levels=c("M","F"))
    ggplot(avg,aes(decade,hgb,colour=sex))+geom_point()+scale_colour_manual(values=c(M="#447241",F="#112233"))
  },
  stop("Unknown control"))
built <- ggplot_build(p)
outdir <- args[4]
dir.create(outdir,showWarnings=FALSE)
for (i in seq_along(built$data)) {
  layer <- built$data[[i]]
  for (nm in names(layer)) if (is.list(layer[[nm]]))
    layer[[nm]] <- vapply(layer[[nm]],function(x) paste(as.character(x),collapse=","),character(1))
  write.table(layer,file.path(outdir,paste0("layer-",i,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
write.table(built$layout$layout,file.path(outdir,"panels.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
if (case=="secondary") {
  axis <- built$layout$panel_params[[1]]$y.sec
  positions <- axis$get_breaks()
  values <- axis$break_info$major_source_user
  stopifnot(isTRUE(all.equal(values,seq(0,1500,300))),max(abs(1500*positions-values))<1e-10)
  ticks <- data.frame(PANEL=1L,primary_position=positions,secondary_value=values,label=axis$get_labels(),
                      title="Cells",factor=1500,primary_scale_position=positions)
  write.table(ticks,file.path(outdir,"secondary-axis.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
grDevices::png(file.path(outdir,"figure.png"),width=960,height=640,res=96)
grid::grid.newpage();grid::grid.draw(ggplot_gtable(built));invisible(grDevices::dev.off())
