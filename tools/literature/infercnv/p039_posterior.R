# Compare observed six-state posterior estimates and normal-probability decisions across two original fits.
# These are summaries of the fitted chains; equality of sample-by-sample MCMC draws is not required.
read_posterior <- function(folder) {
    paths <- list.files(folder, pattern="^MCMC_inferCNV_obj\\.rds$", full.names=TRUE, recursive=TRUE)
    if (!length(paths)) return(NULL)
    stopifnot(length(paths)==1L)
    obj <- readRDS(paths[[1]])
    stopifnot(is(obj,"MCMC_inferCNV"), identical(obj@args$HMM_type,"i6"))
    # inferCNV 1.3.3 saves these probabilities before passing the run-level threshold
    # to filterHighPNormals. The saved object's internal threshold can be zero.
    filter_files <- list.files(folder,pattern="^18_HMM_pred\\.Bayes_Net.*\\.Pnorm_0\\.5\\.infercnv_obj$")
    stopifnot(length(filter_files)==1L)
    threshold <- 0.5
    ids <- as.character(obj@cnv_regions)
    stopifnot(length(ids)==length(obj@cnv_probabilities), length(ids)==length(obj@cell_probabilities))
    unpack <- function(axis, values) {
        if (is.numeric(values)) axis[values] else as.character(values)
    }
    records <- lapply(seq_along(ids), function(i) {
        chain <- obj@cnv_probabilities[[i]]
        cell <- obj@cell_probabilities[[i]]
        site <- obj@cell_gene[[i]]
        cells <- unpack(colnames(obj@expr.data), site$Cells)
        genes <- unpack(rownames(obj@expr.data), site$Genes)
        stopifnot(ncol(chain)==6L, nrow(cell)==6L, ncol(cell)==length(cells),
                  !anyNA(cells), !anyNA(genes), anyDuplicated(cells)==0L,
                  identical(colnames(chain), paste0("theta[",seq_len(6L),"]")),
                  identical(rownames(cell),as.character(seq_len(6L))), all(is.finite(chain)),all(is.finite(cell)))
        list(region=ids[i], cells=cells, genes=genes, draws=nrow(chain), regional_means=colMeans(chain), cell=cell)
    })
    list(records=records, threshold=threshold)
}

compare_posterior <- function(original, packaged) {
    left <- read_posterior(original)
    invisible(gc())
    right <- read_posterior(packaged)
    if (is.null(left) || is.null(right))
        return(list(status="native Monte Carlo object unavailable", present_direct=!is.null(left),present_packaged=!is.null(right)))
    key <- function(x) vapply(x$records,function(r) r$region,"")
    a <- key(left)
    b <- key(right)
    if (anyDuplicated(a) || anyDuplicated(b))
        return(list(status="native region identifiers are nonunique", direct_regions=length(a),packaged_regions=length(b)))
    shared <- intersect(a,b)
    aligned <- 0L
    cell_values <- regional_states <- cross <- regional_filter <- modal <- draws_left <- draws_right <- 0
    largest_site <- largest_cell <- sum_site <- sum_cell <- 0
    for (id in shared) {
        x <- left$records[[match(id,a)]]
        y <- right$records[[match(id,b)]]
        if (!setequal(x$genes,y$genes) || !setequal(x$cells,y$cells)) next
        aligned <- aligned+1L
        z <- y$cell[,match(x$cells,y$cells),drop=FALSE]
        rd <- abs(x$regional_means-y$regional_means)
        cd <- abs(x$cell-z)
        largest_site <- max(largest_site,rd)
        largest_cell <- max(largest_cell,cd)
        sum_site <- sum_site+sum(rd)
        sum_cell <- sum_cell+sum(cd)
        regional_states <- regional_states+length(rd)
        cell_values <- cell_values+length(cd)
        draws_left <- draws_left+x$draws
        draws_right <- draws_right+y$draws
        regional_filter <- regional_filter+as.integer((x$regional_means[3]>left$threshold)!=(y$regional_means[3]>right$threshold))
        cross <- cross+sum((x$cell[3,]>left$threshold)!=(z[3,]>right$threshold))
        modal <- modal+sum(max.col(t(x$cell),ties.method="first")!=max.col(t(z),ties.method="first"))
    }
    list(status="compared matched original posterior regions", direct_regions=length(a), packaged_regions=length(b),
         common_region_identifiers=length(shared), regions_with_same_genes_and_cells=aligned,
         cumulative_draws_direct=draws_left,cumulative_draws_packaged=draws_right,regional_mean_probability_values=regional_states,
         regional_mean_probability_max_abs_difference=if(regional_states) largest_site else NULL,
         regional_mean_probability_mean_abs_difference=if(regional_states) sum_site/regional_states else NULL,
         cell_probability_values=cell_values, cell_probability_max_abs_difference=if(cell_values) largest_cell else NULL,
         cell_probability_mean_abs_difference=if(cell_values) sum_cell/cell_values else NULL,
         cell_region_decisions_compared=cell_values/6, differing_modal_cell_states=modal,
         differing_cell_normal_probability_above_half=cross, differing_removeCNV_normal_region_decisions=regional_filter,
         normal_state=3, normal_probability_threshold=left$threshold)
}
