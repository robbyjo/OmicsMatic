# Independent direct original calls on a systematic marker subset of the released study panel.
args <- commandArgs(TRUE)
root <- normalizePath(args[1]); mode <- args[2]
prefix <- file.path(root, "input", "panel")
pops <- readLines(file.path(root, "input", "populations.txt"))
left <- readLines(file.path(root, "input", "left.txt"))
right <- readLines(file.path(root, "input", "right.txt"))
target <- "Shimao_4k"
exe <- utils::packageVersion("admixtools")
stopifnot(as.character(exe) == "2.0.0")
directory <- file.path(root, "precomp")
if (mode == "source") {
    dest <- file.path(root, "direct"); dir.create(dest)
    x <- admixtools::f2_from_geno(prefix, pops = pops, maxmiss = 0.2, verbose = TRUE)
    saveRDS(x, file.path(dest,"f2.rds"))
    admixtools::extract_f2(prefix, directory, pops = pops, maxmiss = 0.2)
    for (all in c(FALSE, TRUE)) {
        key <- if (all) "allsnps" else "shared"
        set.seed(123)
        r <- admixtools::qpadm(prefix, left, right, target, allsnps = all, return_f4 = TRUE)
        saveRDS(r, file.path(dest,paste0("qpAdm-",key,".rds")))
        set.seed(123)
        if (all) w <- admixtools::qpadm(prefix, c(target,left), right, target = NULL, allsnps = TRUE)
        else w <- admixtools::qpwave(prefix, c(target,left), right)
        saveRDS(w, file.path(dest,paste0("qpWave-",key,".rds")))
    }
    set.seed(123)
    r <- admixtools::qpadm(directory, left, right, target)
    saveRDS(r, file.path(dest, "directory.rds"))
} else {
    pairs <- list(f2 = c("f2.rds","f2-blocks.rds"), directory = c("directory.rds","result.rds"))
    for (m in c("qpAdm","qpWave")) for (t in c("shared","allsnps")) {
        n <- paste(m,t,sep="-");pairs[[n]] <- c(paste0(n,".rds"),"result.rds")
    }
    metrics <- list()
    for (name in names(pairs)) {
        fs <- pairs[[name]]; x <- readRDS(file.path(root,"direct",fs[1]))
        y <- readRDS(file.path(root,mode,name,fs[2]))
        comparison <- all.equal(x, y, tolerance = 1e-12, check.attributes = TRUE)
        if (!isTRUE(comparison)) stop(name,": ",paste(comparison,collapse="; "))
        metrics[[name]] <- if (is.array(x)) list(shape = as.list(dim(x)), comparisons = length(x), identical = identical(x,y))
                           else list(tables = lapply(x, function(v) as.list(dim(v))), identical = identical(x,y))
    }
    fits <- lapply(c("qpAdm-shared","qpAdm-allsnps"), function(n) readRDS(file.path(root,"direct",paste0(n,".rds"))))
    metrics$shared_vs_quartet_specific <- list(original_weights_differ = !identical(fits[[1]]$weights$weight, fits[[2]]$weights$weight),
                                              maximum_abs_weight_change = max(abs(fits[[1]]$weights$weight - fits[[2]]$weights$weight)))
    cat(jsonlite::toJSON(metrics,auto_unbox=TRUE,digits=17))
}
