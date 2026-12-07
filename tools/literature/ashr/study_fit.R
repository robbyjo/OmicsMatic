# Recreate observed P244 contingency inputs and the two original ashr calls.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4) stop("Use study_fit.R REF_DIR PREPARED_DIR ORIGINAL_RDATA NEW_OUTPUT")
refs <- args[1]
prepared <- args[2]
analysis <- args[3]
out <- args[4]
if (!dir.create(out)) stop("Supply a new output directory")
options(digits=17)
write_tsv <- function(dat, path) write.table(dat, file.path(out,path), sep="\t", quote=FALSE,
                                             row.names=FALSE, na="NA")
# Only named upstream function definitions are evaluated. Each selected function
# retains its original body and calls the original R stats::fisher.test.
load_functions <- function(path, names) {
    expressions <- parse(path)
    found <- character()
    for (expr in expressions) {
        if (is.call(expr) && identical(expr[[1]], as.name("<-")) && as.character(expr[[2]])[1] %in% names) {
            eval(expr, envir=.GlobalEnv)
            found <- c(found, as.character(expr[[2]]))
        }
    }
    if (!setequal(found, names)) stop("Missing source functions")
}
load_functions(file.path(refs,"factorEvaluationHelper.R"), "testEnrichment")
load_functions(file.path(refs,"analytical_functions.R"), c("get_dist_point_line","find_curve_elbow"))
env <- new.env()
ids <- load(analysis, envir=env)
stopifnot(identical(ids,"ret.out"))
fit <- env$ret.out
raw_u <- read.table(file.path(refs,"latent.loadings.txt"), header=TRUE, check.names=FALSE)
stopifnot(identical(raw_u$SNPs, as.character(fit$snp.ids)))
text_diff <- max(abs(as.matrix(raw_u[,-1]) - fit$U))
if (text_diff > 1e-12) stop("Unexpected difference between full Zenodo fit and published loadings")
mapping <- read.delim(file.path(prepared,"snp-map.tsv"), stringsAsFactors=FALSE, na.strings=character())
mapping <- mapping[match(fit$snp.ids, mapping$rsid),,drop=FALSE]
stopifnot(identical(mapping$rsid, as.character(fit$snp.ids)))
bg <- unique(mapping$gene)
if (anyNA(bg)) stop("Unexpected missing gene assignment")
factors <- c(4,11,23)
tops <- list()
selection <- list()
for (f in factors) {
    scores <- abs(fit$U[,f])
    x <- data.frame(x=rank(-scores), y=scores)
    x <- x[order(x$x),]
    elbow <- find_curve_elbow(x, plot_curve=FALSE)
    cutoff <- x[ceiling(elbow/3),2]
    ix <- which(scores > cutoff)
    tops[[as.character(f)]] <- unique(mapping$gene[ix])
    selection[[as.character(f)]] <- data.frame(factor=f, elbow_row=elbow, cutoff=cutoff, top_snps=length(ix),
                                                top_genes=length(tops[[as.character(f)]]), background_genes=length(bg))
}
write_tsv(do.call(rbind,selection), "selection.tsv")
write_tsv(data.frame(text_u_max_error=text_diff, snps=nrow(raw_u), factors=ncol(fit$U),
                     traits=nrow(fit$V), ashr=as.character(packageVersion("ashr"))), "versions.tsv")
memberships <- list()
for (name in c("platelet","panglao","enrichr")) {
    members <- read.delim(file.path(prepared,paste0(name,"-members.tsv")), stringsAsFactors=FALSE)
    members <- split(members$gene, factor(members$set, levels=unique(members$set)))
    counts <- list()
    estimates <- list()
    for (f in factors) {
        top <- tops[[as.character(f)]]
        for (g in names(members)) {
            id <- paste0("F",f,"|",g)
            obj <- testEnrichment(top,bg,members[[g]],conf.level=0.9)
            counts[[id]] <- data.frame(id=id, top_in=obj$tab[1,1], top_out=obj$tab[2,1],
                                      background_in=obj$tab[1,2], background_out=obj$tab[2,2])
            estimates[[id]] <- data.frame(id=id, betahat=unname(obj$logOR), sebetahat=obj$logOR_SE,
                                         fisher_OR=unname(obj$test$estimate), fisher_p=obj$test$p.value,
                                         lower=obj$test$conf.int[1], upper=obj$test$conf.int[2])
        }
    }
    effects <- do.call(rbind,estimates)
    write_tsv(do.call(rbind,counts), paste0(name,"-counts.tsv"))
    write_tsv(effects, paste0(name,"-fisher.tsv"))
    write_tsv(effects[c("id","betahat","sebetahat")], paste0(name,"-input.tsv"))
    # Preserve both calls exactly, including all zero-cell rows and all defaults.
    ash <- ashr::ash(effects$betahat,effects$sebetahat)
    write_tsv(cbind(id=effects$id,ash$result),paste0(name,"-ashr.tsv"))
    write_tsv(data.frame(pi=ash$fitted_g$pi,a=ash$fitted_g$a,b=ash$fitted_g$b),paste0(name,"-prior.tsv"))
    saveRDS(ash,file.path(out,paste0(name,"-ash.rds")))
    memberships[[name]] <- members
}
# Check gene overlaps for every selected S11 marker reported for the three factors.
s11 <- read.delim(file.path(prepared,"s11.tsv"),stringsAsFactors=FALSE,check.names=FALSE)
checks <- list()
for (f in factors) {
    for (g in names(memberships$enrichr)) {
        sr <- s11[s11$Factor==paste0("F",f) & s11[["Term name"]]==g,]
        if (nrow(sr)!=1) stop("Expected one source S11 marker per factor")
        published <- strsplit(sr$Genes,",",fixed=TRUE)[[1]]
        observed <- intersect(tops[[as.character(f)]],memberships$enrichr[[g]])
        checks[[paste(f,g)]] <- data.frame(factor=f,set=g,paper_overlap=length(published),
            reconstructed_overlap=length(observed),exact_symbols=setequal(published,observed),
            symmetric_difference=length(setdiff(union(published,observed),intersect(published,observed))),
            paper_Enrichr_OR=sr[["Odds ratio"]],paper_Enrichr_P=sr[["P-value"]])
    }
}
write_tsv(do.call(rbind,checks),"s11-comparison.tsv")
