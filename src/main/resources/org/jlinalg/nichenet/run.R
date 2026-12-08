# SPDX-License-Identifier: GPL-3.0-or-later
# File and option handling for the separately installed original NicheNet functions.
a <- commandArgs(trailingOnly=TRUE)
out <- a[1]; lib <- a[2]; by <- a[3]; top <- as.integer(a[4]); n_targets <- as.integer(a[5])
if (dir.exists(lib)) .libPaths(c(lib,.libPaths()))
loaded <- tryCatch({loadNamespace("nichenetr");TRUE},error=function(e){message(conditionMessage(e));FALSE})
if (!loaded || as.character(packageVersion("nichenetr"))!="2.2.0") {
    writeLines("Install nichenetr 2.2.0 and its R imports. Select --r-library and inspect caller.log for missing packages.",file.path(out,"diagnosis.txt"))
    quit(save="no",status=3L)
}
notes <- character()
add_note <- function(x) notes <<- unique(c(notes,x))
output <- function(x,name) {
    for (k in names(x)) if (is.double(x[[k]])) {
        v <- x[[k]]; x[[k]] <- ifelse(is.na(v),"NA",sprintf("%.17g",v))
    }
    write.table(x,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
symbol_list <- function(path,label) {
    con <- if(grepl("\\.gz$",path,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
    on.exit(close(con)); x <- trimws(readLines(con,warn=FALSE))
    if (!length(x) || any(!nzchar(x)) || any(grepl("\t",x,fixed=TRUE))) stop(paste("Supply one nonempty gene symbol per line for",label))
    if (anyDuplicated(x) && label=="--ligands") stop("Remove duplicate candidate symbols from --ligands")
    if (anyDuplicated(x) && label %in% c("--geneset","--background"))
        add_note(paste("Repeated entries in",label,"were passed to the original evaluation. Confirm that their multiplicity is intended."))
    x
}
table_input <- function(path) {
    if(grepl("\\.rds$",path,ignore.case=TRUE)) return(readRDS(path))
    con <- if(grepl("\\.gz$",path,ignore.case=TRUE)) gzfile(path,"rt") else file(path,"rt")
    on.exit(close(con));read.delim(con,check.names=FALSE,stringsAsFactors=FALSE,quote='"',comment.char="",row.names=NULL)
}
model_input <- function(path) {
    m <- table_input(path)
    if (!grepl("\\.rds$",path,ignore.case=TRUE)) {
        if(ncol(m)<2 || !tolower(names(m)[1]) %in% c("","target","gene"))stop("A wide TSV model starts with a target, gene, or blank header")
        keys <- as.character(m[[1]]); score_names <- names(m)[-1]; m <- m[-1]
        if(any(!vapply(m,is.numeric,logical(1))))stop("Ligand-to-target scores must be numeric")
        m <- as.matrix(m);storage.mode(m)<-"double"; dimnames(m)<-list(keys,score_names)
    }
    if (!is.matrix(m) && !inherits(m,"Matrix")) stop("Provide a target-by-ligand matrix RDS or wide numeric TSV")
    if (is.null(rownames(m)) || is.null(colnames(m)) || !nrow(m) || !ncol(m)) stop("The model needs named target and ligand axes")
    for (v in dimnames(m)) if (anyNA(v) || any(!nzchar(v)) || anyDuplicated(v))stop("Remove empty or duplicate gene names from the model axes")
    m
}
main <- function() {
    m <- model_input(a[6]); g <- symbol_list(a[7],"--geneset"); b <- symbol_list(a[8],"--background"); l <- symbol_list(a[9],"--ligands")
    if (any(!l %in% colnames(m))) stop("Candidate ligands are absent from the model. Match species and symbols; intersect candidates with model columns")
    present <- rownames(m)
    if (any(!g %in% present)) add_note(sprintf("%d gene-set symbols are absent from the target model. Check species and symbol aliases.",sum(!g %in% present)))
    if (any(!b %in% present)) add_note(sprintf("%d background symbols are absent from the target model. Check matching symbols.",sum(!b %in% present)))
    if (any(!g %in% b)) add_note(sprintf("%d gene-set symbols lie outside the supplied background. Upstream includes those entries as positives.",sum(!g %in% b)))
    if (!length(intersect(g,present)) || !length(intersect(setdiff(b,g),present))) stop("The model-matched response needs at least one positive and one background-only target")
    if (any(vapply(l,function(x) any(!is.finite(m[,x])),logical(1)))) stop("Selected model columns contain nonfinite regulatory potentials")
    activity <- nichenetr::predict_ligand_activities(geneset=g,background_expressed_genes=b,ligand_target_matrix=m,potential_ligands=l,single=TRUE)
    cols <- c("test_ligand","auroc","aupr","aupr_corrected","pearson")
    if(!all(cols %in% names(activity)) || nrow(activity)!=length(l) || !setequal(activity$test_ligand,l)) stop("Original caller returned an incomplete activity table")
    raw <- as.data.frame(activity[,cols])
    raw$rank <- rank(-raw[[by]],ties.method="min",na.last="keep")
    sorted <- raw[order(raw$rank,match(raw$test_ligand,l),na.last=TRUE),,drop=FALSE]
    if(any(!is.finite(as.matrix(raw[,cols[-1]])))) add_note("Undefined activity metrics were preserved. Inspect constant score columns and the sizes of the response classes.")
    sel <- if(top==0L) sorted$test_ligand else sorted$test_ligand[is.finite(sorted$rank) & sorted$rank<=top]
    if(!length(sel))stop("No finite rank selected a ligand. Inspect the requested metric and the model's score variation")
    targets <- dplyr::bind_rows(lapply(sel,function(x)nichenetr::get_weighted_ligand_target_links(ligand=x,geneset=g,ligand_target_matrix=m,n=n_targets)))
    empty <- sum(is.na(targets$target))
    if(empty) add_note(sprintf("%d selected ligands had no qualifying target. Their original missing target and weight are preserved.",empty))
    output(sorted,"activities.tsv");output(as.data.frame(targets[,c("ligand","target","weight")]),"target-links.tsv")
    receptor_links <- NULL
    if(length(a)==12L) {
        receptors <- symbol_list(a[10],"--receptors"); edges <- table_input(a[11]); weights <- table_input(a[12])
        if(is.list(weights) && !is.data.frame(weights) && !is.null(weights$lr_sig)) weights <- weights$lr_sig
        if (!is.data.frame(edges)||!all(c("from","to") %in% names(edges))||!is.data.frame(weights)||!all(c("from","to","weight") %in% names(weights)))
            stop("Use from/to for the LR edges and from/to/weight for the weighted LR table or its lr_sig member")
        for (x in list(edges,weights)) if(anyNA(x$from)||anyNA(x$to)||any(!nzchar(x$from))||any(!nzchar(x$to))) stop("Receptor-network endpoints must have nonempty symbols")
        if(!is.numeric(weights$weight)||any(!is.finite(weights$weight))) stop("Weighted receptor edges need finite numeric weights")
        receptor_links <- nichenetr::get_weighted_ligand_receptor_links(sel,receptors,edges,weights)
        output(as.data.frame(receptor_links[,c("from","to","weight")]),"receptor-links.tsv")
        if (!nrow(receptor_links))add_note("No weighted receptor link matched the selected ligands and expressed receptors. Check species, identifiers and candidate selection.")
    }
    saveRDS(list(activities=activity,selected_ligands=sel,targets=targets,receptors=receptor_links),file.path(out,"original.rds"))
    output(data.frame(r_version=as.character(getRversion()),nichenetr=as.character(packageVersion("nichenetr")),model_targets=nrow(m),model_ligands=ncol(m),
        matched_positive=sum(g %in% present),matched_negative=sum(b %in% present & !b %in% g),candidate_ligands=length(l),selected_ligands=length(sel),
        missing_target_rows=empty), "runtime.tsv")
}
code <- tryCatch({
    withCallingHandlers(main(),warning=function(w){message("Upstream warning: ",conditionMessage(w));add_note(conditionMessage(w));invokeRestart("muffleWarning")})
    0L
},error=function(e){message(conditionMessage(e));writeLines(paste(conditionMessage(e),"Inspect caller.log."),file.path(out,"diagnosis.txt"));2L})
writeLines(notes,file.path(out,"warnings.txt"));quit(save="no",status=code)
