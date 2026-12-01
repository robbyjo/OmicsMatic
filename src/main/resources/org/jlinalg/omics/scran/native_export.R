# Export every original result row without altering the original object.
source_file_identity <- function(path) {
    executable <- Sys.which("openssl")
    stopifnot(nzchar(executable))
    result <- system2(executable,c("dgst","-sha256",shQuote(path)),stdout=TRUE)
    stopifnot(length(result)==1L)
    sha <- sub("^.*= ","",result)
    stopifnot(grepl("^[a-f0-9]{64}$",sha))
    list(bytes=unname(file.info(path)$size),sha256=sha)
}

write_ids <- function(values,path) {
    stopifnot(is.character(values),!anyNA(values))
    con <- file(path,"wb");on.exit(close(con))
    writeBin(as.integer(length(values)),con,size=4L,endian="little")
    for(value in values) {
        raw <- charToRaw(enc2utf8(value))
        writeBin(as.integer(length(raw)),con,size=4L,endian="little")
        writeBin(raw,con)
    }
}

export_native <- function(result,input,request,out,hvgs=NULL) {
    stopifnot(dir.create(out))
    write_ids(rownames(input),file.path(out,"feature-ids.bin"))
    write_ids(colnames(input),file.path(out,"cell-ids.bin"))
    tables <- list();total.rows <- 0
    add_table <- function(value,name) {
        stopifnot(is(value,"DataFrame"),nrow(value)==nrow(input))
        numeric.columns <- vapply(value,is.numeric,logical(1))
        if(any(numeric.columns)) {
            # The original nonnumeric per.block container can have NULL row
            # names. Keep that container unchanged in the raw RDS; each
            # numeric leaf still requires its complete original gene names.
            stopifnot(!is.null(rownames(value)),!anyNA(rownames(value)))
            number <- length(tables)+1L;prefix <- sprintf("table-%05d",number)
            names <- colnames(value)[numeric.columns]
            stopifnot(nrow(value)*length(names)*8 <= request$maximum_numeric_bytes)
            total.rows <<- total.rows+nrow(value)
            stopifnot(total.rows<=request$maximum_result_rows)
            write_ids(rownames(value),file.path(out,paste0(prefix,"-ids.bin")))
            con <- file(file.path(out,paste0(prefix,".f64")),"wb")
            tryCatch({
                writeBin(as.integer(c(nrow(value),length(names))),con,size=4L,endian="little")
                for(column in names) writeBin(as.double(value[[column]]),con,size=8L,endian="little")
            },finally=close(con))
            write.table(as.data.frame(value[,names,drop=FALSE]),file.path(out,paste0(prefix,".tsv")),
                sep="\t",row.names=TRUE,col.names=NA,quote=TRUE,na="NA")
            tables[[number]] <<- list(name=name,rows=nrow(value),columns=I(names),
                row_ids=paste0(prefix,"-ids.bin"),numeric=paste0(prefix,".f64"))
        }
        for(column in colnames(value)[!numeric.columns]) {
            child <- value[[column]]
            stopifnot(is(child,"DataFrame"))
            add_table(child,paste0(name,"/",column))
        }
    }
    edges <- NULL
    if(request$operation=="SNN_GRAPH") {
        stopifnot(igraph::vcount(result)==ncol(input),!igraph::is_directed(result),
                  !is.null(igraph::E(result)$weight))
        edge.matrix <- igraph::as_edgelist(result,names=FALSE)
        weights <- igraph::E(result)$weight
        stopifnot(nrow(edge.matrix)==length(weights),nrow(edge.matrix)<=request$maximum_result_rows,
                  nrow(edge.matrix)*24<=request$maximum_numeric_bytes)
        con <- file(file.path(out,"edges.f64"),"wb")
        tryCatch({
            writeBin(as.integer(c(nrow(edge.matrix),3L)),con,size=4L,endian="little")
            for(value in list(edge.matrix[,1L],edge.matrix[,2L],weights))
                writeBin(as.double(value),con,size=8L,endian="little")
        },finally=close(con))
        edges <- list(vertices=igraph::vcount(result),edges=igraph::ecount(result),
                      directed=igraph::is_directed(result),numeric="edges.f64")
    } else if(request$operation=="VARIANCE_HVG") {
        add_table(result,"variance")
        con <- file(file.path(out,"hvg-indices.i32"),"wb")
        tryCatch(writeBin(as.integer(c(length(hvgs),hvgs-1L)),con,size=4L,endian="little"),finally=close(con))
    } else {
        write_ids(as.character(input[[request$groups_column]]),file.path(out,"group-labels.bin"))
        write_ids(names(result),file.path(out,"result-group-ids.bin"))
        for(name in names(result))add_table(result[[name]],paste0("markers/",name))
    }
    jsonlite::write_json(list(schema_version=1L,operation=request$operation,
        features=nrow(input),cells=ncol(input),tables=tables,graph=edges,
        full_original_result_retained=TRUE,no_external_cell_or_feature_subset=TRUE),
        file.path(out,"manifest.json"),auto_unbox=TRUE,pretty=TRUE,null="null")
    invisible(list(tables=length(tables),table_rows=total.rows))
}
