# Numeric controls for original cytomapper rendering and its Shiny brush server.
# Arguments: two-field or full published melanoma SPE, new output directory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, !dir.exists(args[[2]]))
dir.create(args[[2]], recursive=TRUE)
out <- normalizePath(args[[2]])
options(digits=17)
suppressPackageStartupMessages(library(cytomapper))
write_tsv <- function(x,name) {
    write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
data(pancreasImages)
data(pancreasMasks)
data(pancreasSCE)
# Real example image fields distributed with the upstream software.
palette <- c(celltype_A="#FF0000",celltype_B="#00FF00",celltype_C="#0000FF")
grDevices::pdf(file.path(out,"original-plots.pdf"))
pixels <- plotPixels(image=pancreasImages,img_id="ImageNb",colour_by="H3",
                     colour=list(H3=c("black","red")),return_images=TRUE,return_plot=FALSE)
cells <- plotCells(mask=pancreasMasks,object=pancreasSCE,cell_id="CellNb",img_id="ImageNb",
                   colour_by="CellType",colour=list(CellType=palette),return_images=TRUE,return_plot=FALSE)
grDevices::dev.off()
raw <- lapply(pancreasImages, function(i) as.matrix(i[,,"H3"]))
limits <- range(unlist(raw),na.rm=TRUE)
colors <- grDevices::col2rgb(grDevices::colorRampPalette(c("black","red"))(101))/255
cell_colors <- t(grDevices::col2rgb(palette))/255
renders <- do.call(rbind,lapply(seq_along(raw), function(i) {
    arr <- as.array(pixels$images[[i]])
    arr_cells <- as.array(cells$images[[i]])
    mask <- as.matrix(pancreasMasks[[i]])
    intens <- raw[[i]]
    original <- round(100*(intens-limits[1])/diff(limits)) + 1L
    expected <- t(colors[,as.vector(original),drop=FALSE])
    id <- S4Vectors::mcols(pancreasMasks)$ImageNb[i]
    meta <- as.data.frame(SummarizedExperiment::colData(pancreasSCE))
    sub <- meta[meta$ImageNb == id,]
    typ <- as.character(sub$CellType[match(as.vector(mask),sub$CellNb)])
    expected_cell <- matrix(0,nrow=length(mask),ncol=3)
    labelled <- !is.na(typ)
    expected_cell[labelled,] <- cell_colors[typ[labelled],,drop=FALSE]
    errors <- sum(abs(matrix(arr,ncol=3)-expected)>1e-8)
    cell_errors <- sum(abs(matrix(arr_cells,ncol=3)-expected_cell)>1e-8)
    data.frame(image_id=id, pixels=length(mask), signal_components=length(arr),
               annotated_label_pixels=sum(labelled),distinct_annotated_labels=length(unique(mask[labelled])),
               missing_object_pixels=sum(!labelled & mask!=0),zero_mask_pixels=sum(mask==0),
               differing_signal_components=errors,differing_cell_components=cell_errors)
}))
write_tsv(renders,"render-comparison.tsv")
stopifnot(all(renders$differing_signal_components==0),all(renders$differing_cell_components==0))
# Exercise the original Shiny gate on real P040 expression data; these bounds
# are declared controls and do not reproduce the authors' undisclosed manual gates.
spe <- readRDS(args[[1]])
bounds <- vector("list",0)
selected_names <- c("P007_9","P016_8")
for (roi in selected_names) {
    obj <- spe[,as.character(spe$ID)==roi]
    stopifnot(ncol(obj)>0)
    features <- rownames(obj)
    markers <- c("CD11c","CD8")
    if (!("CD8" %in% features)) markers[2] <- "CD8a"
    stopifnot(all(markers %in% features))
    assay_name <- "exprs"
    x <- as.numeric(assay(obj,assay_name)[markers[1],])
    y <- as.numeric(assay(obj,assay_name)[markers[2],])
    # Extrema also test the inclusive upper limits of an actual brush.
    q <- c(unname(quantile(x,c(.5,1),na.rm=TRUE)),unname(quantile(y,c(.5,1),na.rm=TRUE)))
    # Round-trip the printed thresholds before comparison to remove decimal
    # serialization ambiguity at cell values exactly equal to the bound.
    q <- as.numeric(sprintf("%.17g",q))
    brush <- list(xmin=q[1],xmax=q[2],ymin=q[3],ymax=q[4],
                  mapping=list(x=markers[1],y=markers[2]),direction="xy")
    state <- shiny::reactiveValues(object1=obj)
    gated <- shiny::isolate({
        getFromNamespace(".brushObject","cytomapper")(
            list(assay=assay_name,sample=roi,plot_brush1=brush),NULL,state,1L)
        state$object2
    })
    expected <- !is.na(x)&!is.na(y)&x>=q[1]&x<=q[2]&y>=q[3]&y<=q[4]
    stopifnot(any(expected),any(!expected),identical(colnames(gated),colnames(obj)[expected]))
    gate <- metadata(gated)$cytomapper_gate_1
    stopifnot(identical(as.numeric(t(gate$gate)),q),identical(rownames(gate$gate),markers))
    write_tsv(data.frame(cell_id=colnames(obj),x=x,y=y,selected=expected),paste0("gate-",roi,".tsv"))
    bounds[[roi]] <- data.frame(roi=roi,x_marker=markers[1],y_marker=markers[2],
                                xmin=sprintf("%.17g",q[1]),xmax=sprintf("%.17g",q[2]),
                                ymin=sprintf("%.17g",q[3]),ymax=sprintf("%.17g",q[4]),
                                cells=ncol(obj),selected=sum(expected))
}
bounds <- do.call(rbind,bounds)
write_tsv(bounds,"gate-bounds.tsv")
jsonlite::write_json(list(status="PASS",package="cytomapper",version=as.character(packageVersion("cytomapper")),
                         real_image_source="Public bundled pancreasImages, pancreasMasks and pancreasSCE examples",
                         render_comparisons=renders,study_brush=bounds,
                         source_gates_recovered=FALSE),file.path(out,"run.json"),pretty=TRUE,auto_unbox=TRUE)
