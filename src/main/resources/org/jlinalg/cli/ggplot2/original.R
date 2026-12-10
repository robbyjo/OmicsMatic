# Fixed geometry and mapped-column bridge. Inputs are treated as data throughout.
a <- commandArgs(trailingOnly=TRUE)
mode <- a[1]; input <- a[2]; dest <- a[3]; library_dir <- a[4]
rest <- a[-(1:4)]
opts <- if (length(rest)) setNames(as.list(rest[seq(2,length(rest),2)]),rest[seq(1,length(rest),2)]) else list()
getopt <- function(k,default=NULL) if (is.null(opts[[k]])) default else opts[[k]]
skip <- function(message) { cat(message,"\n",file=stderr()); quit(save="no",status=3) }
if (nzchar(library_dir)) {
  .libPaths(c(library_dir,.libPaths()))
  if (!file.exists(file.path(library_dir,"ggplot2","DESCRIPTION"))) skip("The supplied library does not contain ggplot2")
}
if (!requireNamespace("ggplot2",quietly=TRUE)) skip("ggplot2 or one of its dependencies could not be loaded by this Rscript")
version <- as.character(utils::packageVersion("ggplot2"))
if (!is.null(opts[["require-version"]]) && version!=opts[["require-version"]]) skip(paste("Required ggplot2",opts[["require-version"]],"but loaded",version))
suppressPackageStartupMessages(library(ggplot2))
options(digits=17)
tsv <- function(data,name) {
  utils::write.table(data,file.path(dest,name),sep="\t",row.names=FALSE,col.names=TRUE,quote=FALSE,na="NA",fileEncoding="UTF-8")
}
flatten <- function(d) {
  for (nm in names(d)) {
    v <- d[[nm]]
    if (is.list(v)) d[[nm]] <- vapply(v,function(x) paste(as.character(x),collapse=","),character(1))
    else if (is.factor(v)) d[[nm]] <- as.character(v)
  }
  d
}
notices <- character()
note <- function(x) notices <<- unique(c(notices,gsub("[\r\n\t]+"," ",x)))
read_input <- function(f) {
  d <- utils::read.delim(f,check.names=FALSE,colClasses="character",stringsAsFactors=FALSE,
                         na.strings=c("","NA"),fill=FALSE,comment.char="",fileEncoding="UTF-8")
  if (!nrow(d) || any(!nzchar(names(d))) || anyDuplicated(names(d))) stop("Empty data or duplicate/blank column names in ",f)
  d
}
layer_fields <- c("geom","input","x","y","colour","fill","group","position")
if (mode=="layers") {
  spec <- read.delim(input,header=TRUE,check.names=FALSE,colClasses="character",na.strings=NULL,
                     fill=FALSE,quote="",comment.char="",fileEncoding="UTF-8")
  stopifnot(identical(names(spec),layer_fields),nrow(spec)>0)
  spec$input <- vapply(spec$input,function(f) {
    if (!grepl("^(?:/|[A-Za-z]:[/\\\\]|\\\\\\\\)",f,perl=TRUE)) f <- file.path(dirname(input),f)
    normalizePath(f,mustWork=TRUE)
  },character(1))
} else {
  spec <- as.data.frame(setNames(lapply(layer_fields,function(k) getopt(k,"")),layer_fields),stringsAsFactors=FALSE)
  spec$input <- input
}
levels_for <- function(aes) {
  value <- getopt(paste0(aes,"-levels"))
  if (is.null(value)) return(NULL)
  levels <- strsplit(value,",",fixed=TRUE)[[1]]
  if (!length(levels) || any(!nzchar(levels)) || anyDuplicated(levels)) stop("Invalid ordered levels for ",aes)
  levels
}
column <- function(d,name,aes) {
  if (!name %in% names(d)) stop("Unknown column '",name,"' mapped to ",aes)
  value <- d[[name]]
  if (any(grepl("[[:cntrl:]]",value),na.rm=TRUE)) stop("Mapped TSV fields must be single-line values: ",name)
  levels <- levels_for(aes)
  type <- getopt(paste0(aes,"-type"),"auto")
  if (!is.null(levels)) {
    missing <- setdiff(unique(value[!is.na(value)]),levels)
    if (length(missing)) stop("Undeclared ",aes," factor level: ",missing[1])
    return(factor(value,levels=levels))
  }
  if (type=="factor") return(factor(value))
  if (type=="numeric") {
    converted <- suppressWarnings(as.numeric(value))
    if (any(is.na(converted) & !is.na(value) & !value %in% c("NaN","nan"))) stop("Nonnumeric value in column ",name)
    return(converted)
  }
  utils::type.convert(value,as.is=TRUE,tryLogical=FALSE)
}
geoms <- list(point=geom_point,line=geom_line,step=geom_step,bar=geom_bar,col=geom_col,
              tile=geom_tile,boxplot=geom_boxplot,violin=geom_violin,density=geom_density,
              density2d=geom_density_2d,smooth=geom_smooth)
render <- function() {
  if (any(spec$geom=="density2d") && !requireNamespace("MASS",quietly=TRUE)) skip("density2d requires the MASS package")
  if (!version %in% c("3.4.2","4.0.3")) note(paste("Installed release",version,"is outside the two validated original ggplot2 editions. Record it when comparing results."))
  plot <- ggplot()
  labels <- list()
  facet_key <- getopt("facet")
  facets_found <- FALSE
  built_layers <- list()
  for (i in seq_len(nrow(spec))) {
    entry <- as.list(spec[i,,drop=FALSE])
    geom <- entry$geom
    if (!geom %in% names(geoms)) stop("Unknown layer geometry ",geom)
    if (!nzchar(entry$x) || (geom %in% c("bar","density"))==nzchar(entry$y)) stop("Incorrect x/y mapping for ",geom)
    d <- read_input(entry$input)
    mapped <- list()
    original_data <- d
    for (aes in c("x","y","colour","fill","group")) {
      field <- entry[[aes]]
      if (nzchar(field)) {
        internal <- paste0("..ggplot_input_",aes)
        d[[internal]] <- column(original_data,field,aes)
        mapped[[aes]] <- rlang::sym(internal)
        if (is.null(labels[[aes]]) && aes!="group") labels[[aes]] <- field
      }
    }
    if (!is.null(facet_key) && facet_key %in% names(d)) {
      d[["..ggplot_facet"]] <- column(original_data,facet_key,"facet")
      facets_found <- TRUE
    }
    args <- list(data=d,mapping=ggplot2::aes(!!!mapped))
    if (nzchar(entry$position)) {
      if (!geom %in% c("bar","col") || !entry$position %in% c("identity","stack","fill")) stop("Unsupported position for ",geom)
      args$position <- entry$position
    }
    if (geom=="tile" && !is.null(opts[["tile-border"]])) {
      if (nzchar(entry$colour)) stop("Use either a fixed tile border or a mapped colour")
      args$colour <- opts[["tile-border"]]
    }
    if (geom=="smooth" && !is.null(opts[["smooth-method"]])) {
      args$method <- opts[["smooth-method"]]
      args$formula <- y ~ x
    }
    plot <- plot + do.call(geoms[[geom]],args)
    built_layers[[length(built_layers)+1L]] <- data.frame(input_layer=i,geometry=geom)
    if (mode=="input" && geom=="point") {
      for (axis in c("x","y")) {
        lower <- getopt(paste0(axis,"min"))
        if (is.null(lower)) next
        upper <- getopt(paste0(axis,"max"))
        seg <- mapped[intersect(c("x","y","group","colour"),names(mapped))]
        other <- if (axis=="x") "y" else "x"
        d[["..ggplot_interval_min"]] <- column(original_data,lower,axis)
        d[["..ggplot_interval_max"]] <- column(original_data,upper,axis)
        seg[[axis]] <- rlang::sym("..ggplot_interval_min")
        seg[[paste0(axis,"end")]] <- rlang::sym("..ggplot_interval_max")
        seg[[paste0(other,"end")]] <- mapped[[other]]
        plot <- plot + geom_segment(data=d,mapping=ggplot2::aes(!!!seg))
        built_layers[[length(built_layers)+1L]] <- data.frame(input_layer=i,geometry=paste0("segment-",axis))
      }
    }
  }
  if (!is.null(facet_key)) {
    if (!facets_found) stop("No input contains the facet column ",facet_key)
    plot <- plot + facet_wrap(vars(!!rlang::sym("..ggplot_facet")))
  }
  if (!is.null(opts[["tile-border"]]) && !any(spec$geom=="tile")) stop("Tile border requires a tile layer")
  if (!is.null(opts[["smooth-method"]]) && !any(spec$geom=="smooth")) stop("Smooth method requires a smooth layer")
  if (!is.null(opts[["fill-low"]])) {
    if (!any(nzchar(spec$fill))) stop("Fill gradient requires a fill mapping")
    plot <- plot + scale_fill_gradient(low=opts[["fill-low"]],high=opts[["fill-high"]],space="Lab")
  }
  for (aes in c("fill","colour")) {
    value <- getopt(paste0(aes,"-values"))
    if (is.null(value)) next
    if (!any(nzchar(spec[[aes]]))) stop("Manual colour scale has no mapping for ",aes)
    palette <- strsplit(value,",",fixed=TRUE)[[1]]
    levels <- levels_for(aes)
    if (length(palette)!=length(levels)) stop("Manual palette and levels have different lengths for ",aes)
    scale <- if (aes=="fill") scale_fill_manual else scale_colour_manual
    plot <- plot + scale(values=setNames(palette,levels))
  }
  for (axis in c("x","y")) {
    trans <- getopt(paste0(axis,"-transform"),"identity")
    limits <- getopt(paste0(axis,"-limits"))
    secondary <- axis=="y" && !is.null(opts[["secondary-y-factor"]])
    if (!is.null(limits) || trans!="identity" || secondary) {
      ends <- if (is.null(limits)) NULL else as.numeric(strsplit(limits,",",fixed=TRUE)[[1]])
      args <- list(limits=ends)
      if (secondary) {
        factor_y <- as.numeric(opts[["secondary-y-factor"]])
        ticks <- getopt("secondary-y-breaks")
        breaks <- if (is.null(ticks)) waiver() else as.numeric(strsplit(ticks,",",fixed=TRUE)[[1]])
        args$sec.axis <- sec_axis(function(y) y*factor_y,name=getopt("secondary-y-label",waiver()),breaks=breaks)
      }
      transform_name <- if (utils::packageVersion("ggplot2") >= "3.5.0") "transform" else "trans"
      args[[transform_name]] <- trans
      plot <- plot + do.call(if (axis=="x") scale_x_continuous else scale_y_continuous,args)
    }
    labels[[axis]] <- getopt(paste0(axis,"-label"),labels[[axis]])
  }
  if (!is.null(opts$title)) labels$title <- opts$title
  plot <- plot + do.call(labs,labels)
  built <- ggplot_build(plot)
  panel <- built$layout$layout
  names(panel)[names(panel)=="..ggplot_facet"] <- if (is.null(facet_key)) "facet" else facet_key
  tsv(flatten(panel),"panels.tsv")
  report <- list()
  for (i in seq_along(built$data)) {
    data <- built$data[[i]]
    if (!nrow(data)) note(paste("Layer",i,"contains no drawable statistics after ggplot2 processing. Inspect limits, groups and missing data."))
    if (nrow(data) && "outliers" %in% names(data)) {
      for (j in seq_len(nrow(data))) {
        v <- data$outliers[[j]]
        if (length(v)) report[[length(report)+1L]] <- data.frame(layer=i,layer_row=j,outlier_index=seq_along(v),value=v)
      }
    }
    exported <- flatten(data)
    if (!ncol(exported)) exported <- data.frame(PANEL=integer(),group=integer())
    tsv(exported,sprintf("layer-%d.tsv",i))
    if (i==1) file.copy(file.path(dest,"layer-1.tsv"),file.path(dest,"layer.tsv"))
  }
  outliers <- if (length(report)) do.call(rbind,report) else data.frame(layer=integer(),layer_row=integer(),outlier_index=integer(),value=numeric())
  tsv(outliers,"outliers.tsv")
  map <- do.call(rbind,built_layers)
  tsv(data.frame(layer=seq_along(built$data),map,spec[map$input_layer,,drop=FALSE],stat_rows=vapply(built$data,nrow,integer(1))),"layers.tsv")
  show_limits <- function(value) paste(as.character(value),collapse=",")
  trained_labels <- if ("get_labs" %in% getNamespaceExports("ggplot2")) ggplot2::get_labs(plot) else built$plot$labels
  scale_rows <- list()
  for (i in seq_along(built$layout$panel_params)) {
    pp <- built$layout$panel_params[[i]]
    for (axis in c("x","y")) {
      scale_rows[[length(scale_rows)+1L]] <- data.frame(panel=i,axis=axis,
        label=if (is.null(trained_labels[[axis]])) "" else as.character(trained_labels[[axis]]),
        requested_transform=getopt(paste0(axis,"-transform"),"identity"),
        requested_limits=getopt(paste0(axis,"-limits"),""),
        requested_levels=getopt(paste0(axis,"-levels"),""),
        trained_limits=show_limits(pp[[axis]]$get_limits()),display_range=show_limits(pp[[paste0(axis,".range")]]))
    }
  }
  tsv(do.call(rbind,scale_rows),"scales.tsv")
  if (!is.null(opts[["secondary-y-factor"]])) {
    ticks <- list()
    for (i in seq_along(built$layout$panel_params)) {
      pp <- built$layout$panel_params[[i]]
      axis <- pp$y.sec
      positions <- axis$get_breaks()
      values <- axis$break_info$major_source_user
      labels <- axis$get_labels()
      if (length(positions)!=length(values) || length(values)!=length(labels)) stop("Incomplete original secondary axis")
      primary <- pp$y$scale$trans$inverse(positions)
      ticks[[i]] <- data.frame(PANEL=rep.int(i,length(values)),primary_position=primary,
          secondary_value=values,label=as.character(labels),title=rep.int(getopt("secondary-y-label",""),length(values)),
          factor=rep.int(factor_y,length(values)),primary_scale_position=positions)
    }
    tsv(do.call(rbind,ticks),"secondary-axis.tsv")
  }
  w <- as.integer(getopt("width","960"));h <- as.integer(getopt("height","640"))
  dpi <- as.integer(getopt("dpi","96"));format <- getopt("format","png")
  fig <- file.path(dest,paste0("figure.",format))
  if (format=="pdf") grDevices::pdf(fig,width=w/dpi,height=h/dpi,useDingbats=FALSE)
  else grDevices::png(fig,width=w,height=h,res=dpi)
  tryCatch({
    grid::grid.newpage()
    grid::grid.draw(ggplot_gtable(built))
  },finally=grDevices::dev.off())
  pkgs <- c("ggplot2","rlang","scales",if (any(spec$geom=="density2d")) "MASS")
  tsv(data.frame(component=c("R",pkgs),
                 version=c(as.character(getRversion()),vapply(pkgs,function(p) as.character(utils::packageVersion(p)),character(1))),
                 path=c(R.home(),vapply(pkgs,find.package,character(1)))),"runtime.tsv")
}
withCallingHandlers(render(),warning=function(w) {note(conditionMessage(w));invokeRestart("muffleWarning")})
if (length(notices)) writeLines(notices,file.path(dest,"upstream-warnings.txt"))
