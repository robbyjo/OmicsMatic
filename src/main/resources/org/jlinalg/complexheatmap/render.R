# SPDX-License-Identifier: GPL-3.0-or-later
# File and text arguments arrive through a JSON object; none are evaluated as R code.
args <- commandArgs(TRUE)
out <- args[2]
skip <- function(message) { cat(message, "\n", file=stderr()); quit(save="no", status=3L) }
if (nzchar(args[3])) .libPaths(c(args[3], .libPaths()))
if (!requireNamespace("jsonlite", quietly=TRUE)) skip("Select an R library containing jsonlite.")
opts <- jsonlite::read_json(args[1], simplifyVector=TRUE)
if (!requireNamespace("ComplexHeatmap", quietly=TRUE) || !requireNamespace("circlize", quietly=TRUE))
    skip("Install ComplexHeatmap and circlize, then select their library with --r-library.")
version <- as.character(utils::packageVersion("ComplexHeatmap"))
if (version != opts[["expected-version"]]) skip(paste("Select ComplexHeatmap", opts[["expected-version"]], "with --r-library. Found",version))

input <- function(path) {
    con <- if (grepl("\\.gz$",path,ignore.case=TRUE)) gzfile(path,"rt",encoding="UTF-8") else file(path,"rt",encoding="UTF-8")
    on.exit(close(con))
    withCallingHandlers(utils::read.delim(con,colClasses="character",check.names=FALSE,na.strings=character(),
        fill=FALSE,row.names=NULL,strip.white=FALSE,comment.char=""),warning=function(w)stop(conditionMessage(w)))
}
labels <- function(x) {
    if (!length(x) || anyNA(x) || any(!nzchar(trimws(x))) || any(grepl("[[:cntrl:]]",x)) || anyDuplicated(x))
        stop("Labels must be unique nonempty strings without control characters.")
    x
}
aligned <- function(tbl, ids) {
    if (ncol(tbl)<2L) stop("A keyed table requires ID and at least one data column.")
    keys <- labels(tbl[[1L]])
    if (!setequal(keys,ids)) stop("Axis IDs must match the matrix exactly; check case, missing or surplus IDs.")
    tbl[match(ids,keys),,drop=FALSE]
}
num <- function(x,purpose) {
    v <- suppressWarnings(as.numeric(x))
    if(any(!is.finite(v))) stop(paste("Provide finite numeric values for",purpose))
    v
}
tsv <- function(d,file) {
    esc <- function(v) {
        s <- if(is.numeric(v)) sprintf("%.17g",v) else as.character(v)
        s[is.na(v)] <- "NA"
        ix <- grepl('[\t\r\n"]',s)
        s[ix] <- paste0('"',gsub('"','""',s[ix],fixed=TRUE),'"');s
    }
    v <- lapply(d,esc)
    writeLines(c(paste(esc(names(d)),collapse="\t"),if(nrow(d))do.call(paste,c(v,sep="\t")) else character()),file,useBytes=TRUE)
}
notes <- character()
render <- function() {
d <- input(opts$matrix)
if(ncol(d)<2L || nrow(d)<1L) stop("Provide a nonempty feature-by-sample matrix.")
rr <- labels(d[[1L]]); cc <- labels(names(d)[-1])
raw <- as.matrix(d[-1]); missing <- raw=="NA" | raw==""
v <- suppressWarnings(as.numeric(raw)); if(any(!missing & !is.finite(v)))stop("Matrix values must be finite numeric or NA.")
m <- matrix(v,nrow=length(rr),dimnames=list(rr,cc))
if(opts$scale=="row") m <- t(scale(t(m)))
if(opts$scale=="column") m <- scale(m)
if(opts$scale!="none" && any(!missing & !is.finite(m))) stop("Scaling yields undefined values. Remove zero-variance slices or select --scale none.")
palette <- function(color) {
    if(anyNA(color) || any(!nzchar(color)))stop("Empty annotation or palette color.")
    tryCatch(grDevices::col2rgb(color,alpha=TRUE),error=function(e)stop("Use valid named R colors or hexadecimal color strings."))
    color
}
ap <- NULL
if(!is.null(opts[["annotation-colors"]])) {
    ap <- input(opts[["annotation-colors"]])
    if(!identical(names(ap),c("annotation","value","color")) || anyDuplicated(ap[c("annotation","value")]))stop("Use unique annotation,value,color rows.")
    palette(ap$color)
}
key <- function(field) {
    if(is.null(ap))return(NULL)
    q<-ap[ap$annotation==field,,drop=FALSE]
    if(!nrow(q))NULL else setNames(q$color,q$value)
}
list_fields <- function(text) if(is.null(text)||!nzchar(text))character() else strsplit(text,",",fixed=TRUE)[[1]]
consumed <- character()
annotations <- function(axis,ids) {
    arg<-function(x)opts[[paste0(axis,"-",x)]]
    catfields<-list_fields(arg("categorical"));bars<-list_fields(arg("bars"));stack<-arg("stack")
    if(is.null(arg("annotations"))) {
        if(length(catfields)||length(bars)||!is.null(stack))stop("Supply the axis annotation table for its configured fields.")
        return(NULL)
    }
    frame<-aligned(input(arg("annotations")),ids)[-1]; fields<-labels(names(frame))
    if(anyDuplicated(catfields)||anyDuplicated(bars)||!all(c(catfields,bars)%in%fields))stop("Unknown or repeated categorical/bar annotation fields.")
    stackfields<-character(); stackname<-NULL
    if(!is.null(stack)) {
        parts<-strsplit(stack,"=",fixed=TRUE)[[1]]
        if(length(parts)!=2L||!nzchar(parts[1])||parts[1]%in%fields)stop("Use a new stack name and NAME=field1,field2,...")
        stackname<-parts[1];stackfields<-list_fields(parts[2])
        if(length(stackfields)<2L||anyDuplicated(stackfields)||!all(stackfields%in%fields))stop("Supply at least two distinct numeric fields for the stacked bar.")
    }
    if(anyDuplicated(c(catfields,bars,stackfields)))stop("Categorical, bar and stacked component field lists must be disjoint.")
    values<-list();colors<-list()
    for(f in setdiff(fields,stackfields)) {
        x<-frame[[f]]; x[x=="NA" | x==""]<-NA_character_; color<-key(f)
        if(!is.null(color))consumed<<-union(consumed,f)
        if(f%in%bars) {
            v<-num(x,f)
            if(length(color)>1L)stop("A scalar bar annotation accepts a single fill color.")
            values[[f]]<-ComplexHeatmap::anno_barplot(v,which=axis,gp=grid::gpar(fill=if(is.null(color))"grey" else unname(color[1])))
            next
        }
        y<-suppressWarnings(as.numeric(x))
        if(!f%in%catfields && any(!is.na(x)) && all(is.na(x)|is.finite(y))) {
            values[[f]]<-y
            if(!is.null(color)) {
                knots<-num(names(color),f)
                if(length(knots)<2L||any(diff(knots)<=0))stop("Continuous annotation palette breaks must increase strictly.")
                colors[[f]]<-circlize::colorRamp2(knots,unname(color))
            }
        } else {
            if(all(is.na(x)))stop("An annotation field has no observed values.")
            values[[f]]<-factor(x,levels=unique(x))
            if(!is.null(color)) {
                if(!all(x[!is.na(x)]%in%names(color)))stop(paste("Missing named colors for annotation",f))
                colors[[f]]<-color
            }
        }
    }
    if(length(stackfields)) {
        v<-vapply(stackfields,function(f)num(frame[[f]],f),numeric(length(ids)))
        v<-matrix(v,nrow=length(ids),dimnames=list(ids,stackfields))
        if(any(v<0))stop("Stacked count/proportion bars require nonnegative values.")
        color<-key(stackname)
        if(!is.null(color)) {
            consumed<<-union(consumed,stackname)
            if(!all(stackfields%in%names(color)))stop("Missing named fill colors for stacked components.")
        }
        fill<-if(is.null(color))grDevices::hcl.colors(length(stackfields),"Dark 3") else color[stackfields]
        values[[stackname]]<-ComplexHeatmap::anno_barplot(v,which=axis,gp=grid::gpar(fill=fill))
    }
    if(any(names(values)%in%names(formals(ComplexHeatmap::HeatmapAnnotation))))stop("Rename annotation fields that collide with a reserved HeatmapAnnotation parameter.")
    pars<-c(values,list(which=axis))
    if(length(colors))pars$col<-colors
    do.call(ComplexHeatmap::HeatmapAnnotation,pars)
}
split_group<-function(axis,ids) {
    path<-opts[[paste0(axis,"-split")]]
    if(is.null(path))return(NULL)
    tab<-aligned(input(path),ids)
    if(!identical(names(tab),c("id","group")))stop("A split table requires id and group columns.")
    x<-tab$group
    if(any(!nzchar(trimws(x))))stop("Missing split group.")
    factor(x,levels=unique(x))
}
order_axis<-function(axis,ids) {
    path<-opts[[paste0(axis,"-order")]]
    if(is.null(path))return(NULL)
    x<-labels(readLines(path,encoding="UTF-8",warn=FALSE))
    if(!setequal(ids,x))stop(paste("Explicit",axis,"order must be a complete permutation of matrix IDs."))
    match(x,ids)
}
set.seed(opts$seed)
rowsplit<-split_group("row",rr); colsplit<-split_group("column",cc)
rowann<-annotations("row",rr); colann<-annotations("column",cc)
if(!is.null(ap)&&any(!ap$annotation%in%consumed))stop("An annotation palette names an absent field.")
pars<-list(matrix=m,name=opts$name,cluster_rows=opts[["cluster-rows"]],cluster_columns=opts[["cluster-columns"]],
           cluster_row_slices=FALSE,cluster_column_slices=FALSE,
           row_split=rowsplit,column_split=colsplit,right_annotation=rowann,top_annotation=colann,
           show_row_names=opts[["show-row-names"]],show_column_names=opts[["show-column-names"]])
if(!is.null(opts$title))pars$column_title<-opts$title
if(!is.null(opts[["column-title"]]))pars$column_title<-opts[["column-title"]]
if(!is.null(opts[["row-order"]]))pars$row_order<-order_axis("row",rr)
if(!is.null(opts[["column-order"]]))pars$column_order<-order_axis("column",cc)
if(!is.null(opts$colors)) {
    col<-input(opts$colors)
    if(!identical(names(col),c("value","color"))||nrow(col)<2L)stop("Body palette requires at least two value,color rows.")
    val<-num(col$value,"palette breaks")
    if(any(diff(val)<=0))stop("Body palette breaks must increase strictly.")
    pars$col<-circlize::colorRamp2(val,palette(col$color))
}
heatmap<-do.call(ComplexHeatmap::Heatmap,pars)
drawn<-local({
    grDevices::pdf(file.path(out,"heatmap.pdf"),width=opts$width,height=opts$height,useDingbats=FALSE)
    on.exit(grDevices::dev.off())
    ComplexHeatmap::draw(heatmap)
})
axis_out<-function(order,ids,groups,path) {
    i<-as.integer(unlist(order,use.names=FALSE))
    if(!identical(sort(i),seq_along(ids)))stop("Incomplete original draw order.")
    d<-data.frame(position=seq_along(i),id=ids[i],group=if(is.null(groups))rep("",length(i))else as.character(groups[i]),check.names=FALSE)
    tsv(d,file.path(out,path)); i
}
i<-axis_out(ComplexHeatmap::row_order(drawn),rr,rowsplit,"row-order.tsv")
j<-axis_out(ComplexHeatmap::column_order(drawn),cc,colsplit,"column-order.tsv")
tab<-data.frame(id=rr[i],m[i,j,drop=FALSE],check.names=FALSE)
tsv(tab,file.path(out,"matrix.tsv"))
if(length(notes))writeLines(notes,file.path(out,"original-warnings.txt"),useBytes=TRUE)
info<-c(R=as.character(getRversion()),ComplexHeatmap=version,circlize=as.character(utils::packageVersion("circlize")),
       rows=length(rr),columns=length(cc),row_slices=if(is.null(rowsplit))1 else nlevels(rowsplit),
       column_slices=if(is.null(colsplit))1 else nlevels(colsplit),scale=opts$scale,seed=opts$seed)
writeLines(paste(names(info),info,sep="\t"),file.path(out,"runtime.tsv"))
}
withCallingHandlers(render(), warning=function(w) {
    notes <<- unique(c(notes,gsub("[[:cntrl:]]+"," ",conditionMessage(w))))
})
