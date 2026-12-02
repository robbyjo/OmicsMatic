# SPDX-License-Identifier: GPL-3.0-or-later
options(stringsAsFactors=FALSE, digits=17)
a <- commandArgs(trailingOnly=TRUE)
cfg <- as.list(setNames(a[seq(2, length(a), 2)], a[seq(1, length(a), 2)]))
opt <- function(key, default=NULL) if (is.null(cfg[[key]])) default else cfg[[key]]
profile <- cfg$profile
joint <- startsWith(profile, "joint-")
notes <- character()
tryCatch({
    if (!is.null(cfg$library)) {
        if (!file.exists(file.path(cfg$library, "BayesSpace", "DESCRIPTION"))) stop("BayesSpace missing from --library")
        .libPaths(c(cfg$library, .libPaths()))
    }
    suppressPackageStartupMessages(library(BayesSpace))
    if (packageVersion("BayesSpace") != "1.5.1") stop("Require BayesSpace 1.5.1")
    if (joint) suppressPackageStartupMessages(library(harmony))
    if (!joint && packageVersion("xgboost") >= "3.0.0") stop("This archived BayesSpace regression requires the pre-3.0 xgboost interface")
}, error=function(e) {writeLines(conditionMessage(e), "notice.txt"); quit(save="no", status=3)})

emit <- function(x, name) write.table(x, file.path("candidate", name), sep="\t", row.names=FALSE, quote=FALSE, na="NA")
record <- function(x) notes <<- unique(c(notes, x))
coords <- function(sce, fields) {
    if (!all(fields %in% names(colData(sce)))) stop("Missing coordinate or grouping columns: ", paste(setdiff(fields, names(colData(sce))), collapse=", "))
    out <- as.data.frame(colData(sce)[, fields, drop=FALSE])
    if (anyNA(out)) stop("Missing coordinate or grouping value")
    out
}
fit <- function() {
    sce <- if (dir.exists(cfg$input)) readVisium(cfg$input) else readRDS(cfg$input)
    if (!is(sce, "SingleCellExperiment") || !"counts" %in% assayNames(sce)) stop("Expected a SingleCellExperiment containing raw counts")
    if (is.null(colnames(sce)) || anyDuplicated(colnames(sce)) || any(!nzchar(colnames(sce)))) stop("Expected unique spot IDs")
    if (is.null(rownames(sce)) || anyDuplicated(rownames(sce))) stop("Expected unique feature names")
    pos <- coords(sce, c("row","col","imagerow","imagecol"))
    if (!all(vapply(pos, function(x) is.numeric(x) && all(is.finite(x)), logical(1))) ||
        any(pos$row != trunc(pos$row)) || any(pos$col != trunc(pos$col))) stop("Invalid image or array coordinates")
    draws <- as.integer(cfg$iterations)
    seed <- as.integer(cfg$seed)
    chain <- cfg[["save-chain"]] == "true"
    if (joint) {
        sample.field <- opt("sample-field", "Sample")
        image.field <- opt("image-field", sample.field)
        ids <- coords(sce, unique(c(sample.field, image.field)))
        sample <- as.character(ids[[sample.field]])
        image <- as.character(ids[[image.field]])
        if (any(!nzchar(sample)) || any(!nzchar(image)) || length(unique(sample)) < 2) stop("Joint analysis requires two or more samples")
        image.index <- match(image, unique(image)) - 1L
        width <- if (profile == "joint-human") 4L else 8L
        if (max(image.index) >= 10L * width) stop("Too many images for the study coordinate layout")
        if (anyDuplicated(data.frame(image, pos$row, pos$col))) stop("Duplicate spot position in an image")
        sce$row <- pos$row + (image.index %/% width + 1L) * 100L
        sce$col <- pos$col + (image.index %% width + 1L) * 150L
        locations <- paste(sce$row, sce$col)
        if (anyDuplicated(locations)) stop("Study offsets placed two images at the same position")
        for (step in list(c(0,2), c(1,1), c(1,-1))) {
            neighbor <- match(paste(sce$row + step[1], sce$col + step[2]), locations)
            if (any(image[!is.na(neighbor)] != image[neighbor[!is.na(neighbor)]])) stop("Study offsets created cross-image neighbors")
        }
        if (ncol(sce) <= 50 || nrow(sce) <= 50) stop("The joint study profile requires 50 principal components")
        set.seed(seed)
        sce <- spatialPreprocess(sce, platform="Visium", n.PCs=50)
        sce <- RunHarmony(sce, sample.field, verbose=FALSE)
        if (!"HARMONY" %in% reducedDimNames(sce)) stop("Harmony did not produce the HARMONY reduction")
        q <- if (is.null(cfg$clusters)) {
            if (profile == "joint-human") 5:10 else c(15L, 10L, 20L)
        } else {
            tok <- strsplit(cfg$clusters, ",", fixed=TRUE)[[1]]
            if (any(!grepl("^[1-9][0-9]*$", tok))) stop("Invalid cluster list")
            as.integer(tok)
        }
        if (anyNA(q) || any(q < 2 | q >= ncol(sce)) || anyDuplicated(q)) stop("Require distinct cluster counts between 2 and the number of spots minus one")
        results <- data.frame(spot=colnames(sce), sample, image, row=sce$row, col=sce$col)
        for (k in q) {
            burn <- as.integer(opt("burn-in", if (profile=="joint-mouse" && k %in% c(10,20)) 500 else 1000))
            if (burn >= draws) stop("Choose a burn-in below the number of iterations")
            sce <- spatialCluster(sce, use.dimred="HARMONY", platform="Visium", q=k, nrep=draws,
                burn.in=burn, save.chain=chain, chain.fname=file.path("candidate", paste0("cluster-q",k,".h5")))
            results[[paste0("q",k)]] <- sce$spatial.cluster
        }
        emit(results, "clusters.tsv")
        emit(data.frame(spot=colnames(sce), reducedDim(sce,"HARMONY")), "harmony.tsv")
        record("The study selected human q=9 and mouse q=15 by inspecting anatomy. Compare candidate labels with tissue histology before assigning cortical regions. The BayesSpace release used in this paper was unreported.")
    } else {
        if (anyDuplicated(pos[,c("row","col")])) stop("Subspot analysis requires one capture area with unique spot positions")
        burn <- as.integer(opt("burn-in", if (profile=="subspot-paper") 10000 else 1000))
        if (burn >= draws) stop("Choose a burn-in below the number of iterations")
        markers <- c("FNBP1L","KCNG1","SLC35F4","MYO16","XKR4","PENK","PFKFB2","LAMC3")
        if (opt("marker-panel","28") == "29") markers <- append(markers, "RERGL", after=6)
        if (!is.null(cfg$markers)) markers <- readLines(cfg$markers, warn=FALSE)
        if (!length(markers) || any(!nzchar(markers)) || anyDuplicated(markers)) stop("Expected distinct, nonblank marker names")
        if (!all(markers %in% rownames(sce))) stop("Missing requested markers: ", paste(setdiff(markers, rownames(sce)), collapse=", "))
        set.seed(102)
        sce <- spatialPreprocess(sce, platform="Visium", n.PCs=7, n.HVGs=2000, skip.PCA=FALSE, log.normalize=TRUE)
        set.seed(seed)
        sce <- spatialCluster(sce, q=8, platform="Visium", d=7, init.method="mclust", model="t", gamma=3,
            nrep=draws, burn.in=burn, save.chain=chain, chain.fname=file.path("candidate","spot-chain.h5"))
        sub <- spatialEnhance(sce, q=8, platform="Visium", d=7, model="t", gamma=3, jitter_prior=0.3,
            jitter_scale=3.5, nrep=draws, burn.in=burn, save.chain=chain, chain.fname=file.path("candidate","subspot-chain.h5"))
        sub <- enhanceFeatures(sub, sce, feature_names=markers, nrounds=0)
        y <- as.matrix(logcounts(sub)[markers,,drop=FALSE])
        if (ncol(sub) != 6L*ncol(sce) || !all(is.finite(y))) stop("Incomplete subspot predictions")
        emit(data.frame(spot=colnames(sce), cluster=sce$spatial.cluster, reducedDim(sce,"PCA")), "spots.tsv")
        emit(data.frame(subspot=colnames(sub), parent=colnames(sce)[sub$spot.idx], subspot_index=sub$subspot.idx,
            row=sub$row, col=sub$col, imagerow=sub$imagerow, imagecol=sub$imagecol, cluster=sub$spatial.cluster,
            reducedDim(sub,"PCA")), "subspots.tsv")
        emit(data.frame(subspot=colnames(sub), t(y), check.names=FALSE), "expression.tsv")
        emit(data.frame(marker=markers, positive_subspots=rowSums(y>0), total_subspots=ncol(y)), "positive.tsv")
        if (opt("marker-panel","28") == "29") {
            long <- data.frame(script_marker=rep(markers, each=ncol(y)), matrix_marker=rep(markers,ncol(y)),
                subspot=rep(colnames(y), each=nrow(y)), value=as.vector(y))
            emit(long[long$value>0,], "script29-positive.tsv")
            record("Script 29 repeats each marker name by the number of subspots while flattening the expression matrix column-wise. Its labels can differ from the measured genes. Compare script_marker and matrix_marker in script29-positive.tsv. positive.tsv uses the matrix gene names.")
        }
        record("The paper reports 100000 iterations and 10000 burn-in. Archived scripts 28 and 29 specify 10000 and 1000. Both draw counts and the selected profile are recorded. Confirm the intended profile before interpreting a result.")
    }
    writeLines(capture.output(sessionInfo()), file.path("candidate","session.txt"))
    record(paste("Completed profile",profile,"with",draws,"iterations."))
}
tryCatch(withCallingHandlers(fit(), warning=function(w) {
    record(paste("R warning:", conditionMessage(w)))
}), error=function(e) {writeLines(c(notes,conditionMessage(e)), "notice.txt"); quit(save="no", status=2)})
writeLines(notes, "notice.txt")
