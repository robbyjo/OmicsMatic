# Verify rendered pixels against independently computed ggplot_build layer geometry.
a<-commandArgs(TRUE);root<-a[1];native<-a[2];result<-a[3];sheet<-a[4]
cases<-c("box","box_edge","box_limits","point","point_log1p","line","step","tile","violin","density")
read<-function(f)read.delim(f,check.names=FALSE,na.strings="NA",stringsAsFactors=FALSE)
rg<-function(values){
  v<-values[is.finite(values)];if(!length(v))return(c(0,1))
  r<-range(v);pad<-if(r[1]==r[2]).5 else diff(r)*.05;r+c(-pad,pad)
}
rows<-list()
for(v in c("3.4.2","4.0.3"))for(name in cases){
  rr<-file.path(root,paste0("r-",v));ref<-read(file.path(rr,paste0(name,".tsv")))
  im<-png::readPNG(file.path(native,paste0(v,"-",name),"figure.png"))
  original<-png::readPNG(file.path(rr,paste0(name,".png")))
  stopifnot(identical(dim(im)[1:2],c(640L,960L)),identical(dim(original)[1:2],c(640L,960L)))
  xs<-unlist(ref[intersect(c("x","xmin","xmax"),names(ref))],use.names=FALSE)
  ys<-unlist(ref[intersect(c("y","ymin","ymax"),names(ref))],use.names=FALSE)
  if("outliers"%in%names(ref))ys<-c(ys,suppressWarnings(as.numeric(unlist(strsplit(as.character(ref$outliers),",",fixed=TRUE)))))
  if(name%in%c("violin","box","box_limits","tile"))xs<-c(xs,.5,2.5)
  if(name=="box_edge")xs<-c(xs,.5,3.5)
  if(name=="tile")ys<-c(ys,.5,2.5)
  if(name=="density")ys<-c(ys,0)
  if(name=="box_limits")ys<-log10(c(48,82))
  xr<-rg(xs);yr<-rg(ys);count<-length(unique(ref$PANEL));nr<-ceiling(count/min(count,3));nc<-ceiling(count/nr)
  legend<-name%in%c("box","tile","point","density")
  cw<-floor((960-(if(legend)175 else 20)-10)/nc);ch<-floor((640-55)/nr)
  checked<-passed<-0L
  inspect<-function(x,y,panel,colour=NULL){
    left<-61+((panel-1)%%nc)*cw;top<-47+((panel-1)%/%nc)*ch
    px<-round(left+(cw-62)*(x-xr[1])/diff(xr))+1;py<-round(top+(ch-55)*(1-(y-yr[1])/diff(yr)))+1
    window<-im[(py-2):(py+2),(px-2):(px+2),1:3,drop=FALSE]
    if(is.null(colour))ok<-any(apply(window,1:2,function(z)max(z)<.55 || max(z)-min(z)>.25))
    else ok<-any(apply(window,1:2,function(z)max(abs(z*255-grDevices::col2rgb(colour)[,1]))<1.5))
    checked<<-checked+1L;passed<<-passed+as.integer(ok)
  }
  if(startsWith(name,"box")){
    for(i in seq_len(nrow(ref)))inspect(ref$x[i],ref$middle[i],ref$PANEL[i])
  }else if(name=="tile"){
    for(i in seq_len(nrow(ref)))inspect(ref$x[i],ref$y[i],ref$PANEL[i],ref$fill[i])
    for(pixel in c(0L,18L,36L,54L,71L)) {
      expected<-scales::gradient_n_pal(c("white","#447241"))(1-pixel/71)
      measured<-im[55L+pixel,795L,1:3]
      stopifnot(max(abs(255*measured-grDevices::col2rgb(expected)[,1]))<=1)
      checked<-checked+1L;passed<-passed+1L
    }
    enc<-round(original[,,1]*255)*65536+round(original[,,2]*255)*256+round(original[,,3]*255)
    for(col in unique(ref$fill))stopifnot(sum(enc==strtoi(sub("#","",col),16L))>2000)
  }else if(name %in% c("line","step","density","violin")){
    for(df in split(ref,interaction(ref$PANEL,ref$group,drop=TRUE))){
      if(name=="violin"){
        df<-df[order(df$y),]
        for(i in unique(round(seq(2,nrow(df)-1,length.out=min(20,nrow(df)-2)))))
          for(sign in c(-1,1))inspect(df$x[i]+sign*(df$xmax[i]-df$x[i])*df$violinwidth[i],df$y[i],df$PANEL[i])
      }else{
        df<-df[order(df$x),];if(nrow(df)<2)next
        for(i in unique(round(seq(1,nrow(df)-1,length.out=min(20,nrow(df)-1))))){
          x<-(df$x[i]+df$x[i+1])/2;y<-if(name=="step")df$y[i]else(df$y[i]+df$y[i+1])/2
          inspect(x,y,df$PANEL[i])
        }
      }
    }
  }else for(i in seq_len(nrow(ref)))inspect(ref$x[i],ref$y[i],ref$PANEL[i])
  if(checked<1 || passed!=checked)stop(v," ",name,": ",passed," of ",checked," expected marks visible")
  rows[[length(rows)+1]]<-data.frame(version=v,case=name,png_width=960L,png_height=640L,expected_locations=checked,visible_locations=passed)
}
write.table(do.call(rbind,rows),result,sep="\t",row.names=FALSE,quote=FALSE)
grDevices::png(sheet,width=1400,height=2240,type="cairo",bg="white");grid::grid.newpage()
grid::pushViewport(grid::viewport(layout=grid::grid.layout(7,2)));ix<-0L
for(name in c("box","violin","density","tile","line","step","point")){
  ix<-ix+1L
  for(j in 1:2){
    grid::pushViewport(grid::viewport(layout.pos.row=ix,layout.pos.col=j))
    path<-if(j==1)file.path(root,"r-4.0.3",paste0(name,".png"))else file.path(native,paste0("4.0.3-",name),"figure.png")
    grid::grid.raster(png::readPNG(path),height=grid::unit(.89,"npc"),y=.46,interpolate=TRUE)
    grid::grid.text(paste(name,if(j==1)"ggplot2 4.0.3"else"Java"),y=.98,gp=grid::gpar(fontsize=12))
    grid::popViewport()
  }
}
grDevices::dev.off()
