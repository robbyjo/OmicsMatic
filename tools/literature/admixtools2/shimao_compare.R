#!/usr/bin/env Rscript
# Compare a paired direct/packaged study directory and emit only aggregate results.
suppressPackageStartupMessages(library(admixtools))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5) stop("Use STUDY_DIR INPUT_MAP.tsv FIXED_DIR JAR OUTPUT.json")
study <- normalizePath(args[1]); input_map <- read.delim(args[2], colClasses="character")
fixed <- normalizePath(args[3]); jar <- normalizePath(args[4]); output <- args[5]
if (file.exists(output)) stop("Select a new output path")
from_study <- function(...) file.path(study, ...)
json <- function(path) jsonlite::fromJSON(path)
rds <- function(dir,name) readRDS(file.path(dir,name))
edge_table <- function(graph) igraph::as_data_frame(graph, what="edges")[,c("from","to")]
published_free <- c(115.20,74.75,44.58,25.06,16.58,12.36,11.30,6.79,7.72)
published_bounded <- c(115.20,44.64,31.19,24.10)
bounds <- read.delim(from_study("graph-study","deep-unadmixed.tsv"))
f2 <- rds(study,"study-f2.rds")
stopifnot(identical(f2,rds(from_study("pack-f2"), "f2-blocks.rds")), identical(dim(f2), c(10L,10L,711L)))
topology <- c("S9a","S9b","S9c","S9d")
published <- list(numeric(), c("N7/M1"=.88,"N4/M1"=.12),
                  c("N8/M1"=.85,"N4/M1"=.15,"N6/M2"=.36,"N10/M2"=.64),
                  c("N6/M1"=.71,"N8/M1"=.29,"N10/M2"=.78,"N5/M2"=.22,"N9/M3"=.73,"N11/M3"=.27))
fixed_fits <- lapply(seq_along(topology),function(i) {
    panel <- topology[i]
    a <- rds(fixed,paste0(panel,"-fit.rds")); b <- rds(from_study(paste0("pack-fit-",i-1L)),"result.rds")
    stopifnot(identical(names(a),names(b)),all(vapply(names(a),function(k)identical(a[[k]],b[[k]]),logical(1))))
    idx <- a$edges$type=="admix"
    weights <- a$edges[idx,c("from","to","weight")]
    keys <- paste(weights$from,weights$to,sep="/")
    stopifnot(setequal(keys,names(published[[i]])))
    weights$figure_fraction <- if (nrow(weights)) as.numeric(published[[i]][keys]) else numeric()
    weights$difference_percentage_points <- 100*(weights$weight-weights$figure_fraction)
    list(panel=panel, mixtures=i-1L, seed=71900L+i, published_score=published_bounded[i],
         fitted_score=a$score, worst_absolute_f4_z=max(abs(a$f4$z)),
         direct_and_packaged_identical=TRUE, edges=nrow(a$edges), f2_rows=nrow(a$f2), f3_rows=nrow(a$f3),
         f4_rows=nrow(a$f4), mixture_edge_weights=weights)
})
compare_search <- function(index) {
    entry <- input_map[index,]
    phase <- entry$phase; m <- as.integer(entry$mixtures)
    if (!phase %in% c("free","constrained")) stop("Invalid search phase")
    expected <- if (phase=="free") published_free else published_bounded
    stopifnot(m>=0, m<length(expected))
    a <- rds(from_study(entry$direct),"models.rds")
    pkg <- from_study(entry$packaged)
    b <- rds(pkg,"result.rds")
    fields <- setdiff(names(a),"graph")
    stopifnot(identical(names(a),names(b)), identical(a[,fields], b[,fields]), nrow(a)==nrow(b))
    same_graph <- function(x,y) identical(edge_table(x),edge_table(y)) &&
        identical(igraph::as_data_frame(x,"vertices")$name,igraph::as_data_frame(y,"vertices")$name)
    stopifnot(all(mapply(same_graph, a$graph, b$graph)))
    ok <- if (phase=="free") rep(TRUE,nrow(a)) else
        vapply(a$graph,admixtools::satisfies_numadmix,logical(1),admix_constraints=bounds)
    models <- read.delim(file.path(pkg,"models.tsv"), check.names=FALSE, na.strings="NA")
    stopifnot(identical(ok,models$constraints_satisfied),identical(unname(a$hash),unname(models$hash)),
              identical(unname(a$score),unname(models$score)))
    best <- which.min(ifelse(ok & is.finite(a$score),a$score,Inf))
    mixtures <- vapply(a$graph,function(g) sum(igraph::degree(g,mode="in")>1),integer(1))
    exact <- which(ok & is.finite(a$score) & mixtures==m)
    if (!length(exact)) stop("No eligible model with the stated number of admixture nodes")
    exact_best <- exact[which.min(a$score[exact])]
    receipt <- json(file.path(pkg,"original-result.json"))
    stopifnot(receipt$best_model==best,receipt$eligible_models==sum(ok),
              abs(receipt$best_score-a$score[best])<1e-11,
              same_graph(a$graph[[best]],rds(pkg,"best-graph.rds")))
    summary <- read.delim(from_study(entry$direct,"summary.tsv"))
    stopifnot(summary$candidates==nrow(a),summary$eligible_candidates==sum(ok),
              abs(summary$score-a$score[best])<1e-11)
    list(phase=phase, mixtures=m, seed=as.integer(summary$seed), last_recorded_generation=max(a$generation),
         best_generation=a$generation[best], candidates=nrow(a), eligible=sum(ok),
         nonfinite_score_candidates=sum(!is.finite(a$score)),
         source_best_score=min(a$score[is.finite(a$score)]), eligible_best_score=a$score[best],
         winner_mixtures=mixtures[best], candidate_mixture_range=range(mixtures),
         eligible_with_exact_mixtures=length(exact), exact_mixture_best_score=a$score[exact_best],
         exact_mixture_best_hash=unname(a$hash[exact_best]), published_score=expected[m+1L],
         optimum_source_topology_hash=unname(a$hash[best]),
         candidate_hashes_scores_fitted_edges_and_topologies_identical=TRUE,
         winner_edges=edge_table(a$graph[[best]]))
}
if (nrow(input_map)!=13 || anyDuplicated(input_map[,c("phase","mixtures")])) stop("Provide all 13 distinct study searches")
results <- lapply(seq_len(nrow(input_map)),compare_search)
report <- list(paper_doi="10.1038/s41586-025-09799-x",source_version=as.character(packageVersion("admixtools")),
               jar_sha256=digest::digest(file=jar,algo="sha256"),
               panel=json(from_study("graph-study","panel.json")), f2_dimensions=dim(f2),
               retained_sites=558909L, polymorphic_sites=483102L, f2_identical=TRUE,
               numstart_fixed=10L, stop_gen_search=100L, fixed_topology_fits=fixed_fits, searches=results)
jsonlite::write_json(report,output,pretty=TRUE,auto_unbox=TRUE,digits=NA,na="null")
