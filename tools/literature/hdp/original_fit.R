# Independent calls into unmodified nicolaroberts/hdp 0.1.5.
# Inputs and full posterior objects must be written to private storage.
args <- commandArgs(TRUE)
if (length(args) != 2L) stop("Usage: original_fit.R CASE NEW_DIRECTORY")
case <- args[[1]]
out <- args[[2]]
if (dir.exists(out)) stop("Select a new output directory")
dir.create(out, recursive=TRUE)
library(hdp)
stopifnot(as.character(packageVersion("hdp")) == "0.1.5")
data(mut_count)
write_tsv <- function(x, name) write.table(x, file.path(out, name), sep="\t", quote=FALSE, row.names=FALSE)
samples <- rownames(mut_count)
categories <- colnames(mut_count)
write_tsv(data.frame(category=categories), "categories.tsv")

if (case %in% c("mut_example_multi","luad_multi","one_original_chain")) {
    if (case == "luad_multi") {
        data(luad_multi)
        raw <- luad_multi
        node_names <- c("root", sprintf("prior_%02d",1:30),"lung",samples[1:100])
    } else {
        data(mut_example_multi)
        raw <- if (case == "one_original_chain") chains(mut_example_multi)[[1]] else mut_example_multi
        node_names <- c("root", "lung", "ovarian", "melanoma", samples)
    }
    state <- if (is(raw,"hdpSampleChain")) final_hdpState(raw) else final_hdpState(chains(raw)[[1]])
    stopifnot(length(node_names) == numdp(state))
    write_tsv(data.frame(node=node_names), "names.tsv")
    saveRDS(raw, file.path(out,"input.rds"))
    answer <- hdp_extract_components(raw, cos.merge=0.90,min.sample=1)
} else {
    prior <- case == "prior_conditioned"
    if (!prior && case != "de_novo") stop("Unknown software control")
    # All 300 published catalogs for de novo sampling. The prior control uses all
    # 96 channels for eight named slots in each of the three original cancer groups.
    ix <- if (prior) c(1:8,101:108,201:208) else seq_len(nrow(mut_count))
    x <- mut_count[ix,,drop=FALSE]
    counts <- as.data.frame(x,check.names=FALSE)
    write_tsv(data.frame(sample=rownames(x), counts, check.names=FALSE), "counts.tsv")
    grouped <- c("lung","ovarian","melanoma")
    per_group <- length(ix) %/% 3
    names <- c("root",grouped,rownames(x))
    parent <- c(0L, rep(1L,3), rep(2:4, each=per_group))
    cp <- c(1L, rep(2L,3), rep(3:5, each=per_group))
    write_tsv(data.frame(node=names,parent=c(".",names[parent[-1]]),cp=cp), "nodes.tsv")
    aseed <- c(200L,400L)
    sseed <- c(1000L,2000L)
    write_tsv(data.frame(chain=c("c1","c2"), activation_seed=aseed, sampling_seed=sseed), "chains.tsv")
    if (prior) {
        # Deliberately constructed probability vectors. Different realized rounded
        # totals (5 and 6) avoid the historic equal-row apply() simplification.
        priors <- matrix(0,nrow=96,ncol=2)
        priors[1:3,1] <- c(.6,.3,.1)
        priors[8:10,2] <- c(.35,.35,.30)
        ptab <- as.data.frame(t(priors))
        names(ptab) <- categories
        write_tsv(data.frame(signature=c("technical_A","technical_B"),ptab,check.names=FALSE),"priors.tsv")
        set.seed(123)
        state <- hdp_prior_init(priors, rep(5,2), rep(1,96), c(1,1),c(1,1))
        stopifnot(identical(as.integer(vapply(dp(state)[pseudoDP(state)],numdata,integer(1))),c(5L,6L)))
        state <- hdp_addconparam(state, rep(1,5), rep(1,5))
        offset <- numdp(state)
        parents <- parent + offset
        parents[1] <- 1L
        state <- hdp_adddp(state,length(names),parents,cp+2L)
        node_names <- c("prior_root","technical_A","technical_B",names)
    } else {
        offset <- 0L
        state <- hdp_init(parent, cp, rep(1,96), rep(1,5), rep(1,5))
        node_names <- names
    }
    leaf <- offset + 4L + seq_len(nrow(x))
    state <- hdp_setdata(state,leaf,counts)
    stopifnot(all(vapply(dp(state)[leaf],numdata,integer(1)) == rowSums(x)))
    for (i in seq_along(leaf)) stopifnot(all(tabulate(dp(state)[[leaf[i]]]@datass,96L)==x[i,]))
    chain_runs <- lapply(seq_along(sseed), function(i) {
        live <- dp_activate(state, offset + seq_along(names), 6L, seed=aseed[i])
        hdp_posterior(live, burnin=15L,n=6L, space=4L,cpiter=2L,seed=sseed[i])
    })
    raw <- hdp_multi_chain(chain_runs)
    saveRDS(raw,file.path(out,"input.rds"))
    answer <- hdp_extract_components(raw,cos.merge=0.90,min.sample=1)
    write_tsv(data.frame(node=node_names),"names.tsv")
}
saveRDS(answer,file.path(out,"direct.rds"))
cat("PASS",case, "components",numcomp(answer),"nodes",length(comp_dp_counts(answer)),
    "categories",ncol(comp_categ_counts(answer)[[1]]),"draws",nrow(comp_categ_counts(answer)[[1]]),"\n")
