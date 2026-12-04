# Independent reconciliation of the Java output, original SQLite rows, and paper tables.
suppressPackageStartupMessages({library(data.table);library(RSQLite);library(jsonlite)})
stopifnot(length(commandArgs(trailingOnly=TRUE))==1L)
setwd(commandArgs(trailingOnly=TRUE)[1])
list <- fread("all-models.tsv")
source <- rbindlist(lapply(seq_len(nrow(list)), function(i) {
    db <- dbConnect(SQLite(), paste0("file:", list$database[i], "?mode=ro"),flags=SQLITE_RO)
    on.exit(dbDisconnect(db))
    tab <- as.data.table(dbGetQuery(db, "SELECT e.gene,e.n_snps_in_model AS snps,e.[pred.perf.R2] AS r2,e.[pred.perf.pval] AS p,e.[pred.perf.qval] AS q,f.gene_type FROM extra e LEFT JOIN extra_full f ON f.gene=e.gene"))
    tab[, ancestry := list$ancestry[i]]
    tab[, model := list$model[i]]
    tab
}))
setkey(source, ancestry, model, gene)
stopifnot(!anyDuplicated(source,by=key(source)))
source[,adjusted := p.adjust(p, method="BH"),by=ancestry]
select <- function(n,r2,q) fifelse(is.na(n) | is.na(r2) | is.na(q),"unassessable",fifelse(n>0 & r2>=0.01 & q<=0.05,"selected","excluded"))
source[, independent_decision := select(snps,r2,adjusted)]
source[, deposited_decision := select(snps,r2,q)]
for (mode in c("within-ancestry","deposited")) {
    actual <- fread(file.path(mode, "results/models.tsv"), na.strings="NA")
    setkey(actual,ancestry,model,gene)
    stopifnot(identical(source[,.(ancestry,model,gene)],actual[,.(ancestry,model,gene)]))
    expected_q <- if (mode=="within-ancestry") source$adjusted else source$q
    expected_decision <- if (mode=="within-ancestry") source$independent_decision else source$deposited_decision
    compare <- function(a,b) {
        stopifnot(identical(is.na(a),is.na(b)),max(c(0,abs(a-b)),na.rm=TRUE)<1e-12)
    }
    compare(actual$n_snps_in_model,source$snps);compare(actual$cv_p,source$p);compare(actual$cv_r2,source$r2)
    compare(actual$analysis_q,expected_q);compare(actual$deposited_q,source$q)
    stopifnot(all(actual$decision==expected_decision))
}
published <- fread("published-models.tsv")
setkey(published,ancestry,model,gene)
stopifnot(!anyDuplicated(published,by=key(published)))
published[, published := TRUE]
comparison <- merge(source,published[,.(ancestry,model,gene,published,paper_r2=r2,paper_p=p,paper_q=q,paper_snps=snps)],
                    by=c("ancestry","model","gene"),all=TRUE)
comparison[is.na(published),published:=FALSE]
comparison[, native_selected := !is.na(independent_decision) & independent_decision=="selected"]
comparison[, stored_selected := !is.na(deposited_decision) & deposited_decision=="selected"]
by_model <- comparison[,.(database_rows=sum(!is.na(independent_decision)),published=sum(published),
                          native=sum(native_selected),native_and_published=sum(native_selected & published),
                          native_only=sum(native_selected & !published),publication_only=sum(!native_selected & published),
                          stored=sum(stored_selected),stored_and_published=sum(stored_selected & published),
                          published_coding=sum(published & gene_type=="protein_coding",na.rm=TRUE),
                          native_coding=sum(native_selected & gene_type=="protein_coding",na.rm=TRUE)),by=.(ancestry,model)]

fwrite(comparison,"paper-gene-comparison.tsv.gz",sep="\t",na="NA",compress="gzip")
controls <- fromJSON("paper-controls.json",simplifyVector=FALSE)
from_tables <- vapply(controls$published_counts,as.numeric,numeric(1))
by_model[, summary_table_genes := as.integer(from_tables[paste(ancestry,model)])]
stopifnot(!anyNA(by_model$summary_table_genes), nrow(by_model)==length(from_tables))
by_model[, summary_minus_gene_table := summary_table_genes-published]
fwrite(by_model,"paper-model-comparison.tsv",sep="\t")
counts_match <- by_model$published == by_model$summary_table_genes
level <- function(model) sub("-.*","",model)
# Supplementary Table S10 specifies coding genes for the hierarchy in Fig. 1b.
# Calculate BH on the complete tested family before restricting the reported hierarchy.
figure <- fread(text=controls$figure_data[["Fig1B.csv"]])
figure[, figure_genes:=SharedGenes+BestGeneR2+UniqueGenes]
setnames(figure,"YAxis_Label","level")
summarize_level <- function(x) {
    group <- x[,.(best_r2=max(r2)),by=.(gene,level=level(model))]
    group[,`:=`(levels=.N,highest=max(best_r2)),by=gene]
    group[,n_highest:=sum(best_r2==highest),by=gene]
    group[,.(genes=.N,unique_genes=sum(levels==1),best_shared_genes=sum(levels>1 & best_r2==highest & n_highest==1),
             tied_for_best=sum(levels>1 & best_r2==highest & n_highest>1),other_shared_genes=sum(best_r2<highest)),by=level]
}
figure_rows <- rbindlist(lapply(c("native","published"),function(selection) {
    keep <- if (selection=="native") comparison$native_selected else comparison$published
    selected <- comparison[ancestry=="EUR" & keep]
    # Workbook precision is the appropriate ranking basis for the published-table reconstruction.
    if (selection=="published") selected[,r2:=paper_r2]
    all_genes <- selected[,.(all_gene_types=uniqueN(gene)),by=.(level=level(model))]
    coding <- summarize_level(selected[gene_type=="protein_coding"])
    out <- merge(merge(coding,all_genes,by="level"),figure,by="level",all=TRUE)
    out[, source:=selection]
    out
}))
fwrite(figure_rows,"figure1b-comparison.tsv",sep="\t")
summary <- comparison[,.(database_rows=sum(!is.na(independent_decision)),published=sum(published),
                         native=sum(native_selected),shared=sum(native_selected & published),
                         native_only=sum(native_selected & !published),publication_only=sum(!native_selected & published),
                         stored=sum(stored_selected),shared_stored=sum(stored_selected & published)),by=ancestry]
paired <- comparison[published & !is.na(independent_decision)]
metric_comparison <- paired[,.(rows=.N, snp_counts_equal=sum(snps==paper_snps,na.rm=TRUE),
                              max_absolute_cv_r2_difference=max(abs(r2-paper_r2),na.rm=TRUE),
                              max_absolute_cv_p_difference=max(abs(p-paper_p),na.rm=TRUE),
                              max_absolute_ancestry_q_difference=max(abs(adjusted-paper_q),na.rm=TRUE),
                              max_absolute_deposited_q_difference=max(abs(q-paper_q),na.rm=TRUE)),by=ancestry]
result <- list(models=nrow(list),database_rows=nrow(source),published_gene_model_pairs=nrow(published),
               matching_S4_S6_and_all_S7_S9_counts=sum(counts_match),
               matching_S4_S6_and_coding_S7_S9_counts=sum(by_model$published_coding==by_model$summary_table_genes),
               matching_S4_S6_and_native_coding_counts=sum(by_model$native_coding==by_model$summary_table_genes),
               model_counts_compared=nrow(by_model),published_rows_missing_deposited_biotype=sum(comparison$published & is.na(comparison$gene_type)),
               published_rows_with_displayed_q_above_0_05=sum(published$q>.05),
               published_rows_with_r2_below_0_01=sum(published$r2<.01),
               published_rows_with_zero_predictors=sum(published$snps<=0),
               native_decisions_match_independent_R_both_modes=TRUE,
               by_ancestry=summary,publication_metrics_by_ancestry=metric_comparison)
# The CLI emits manifest order. Compute the scalar independently using aligned keys.
actual <- fread("within-ancestry/results/models.tsv")
setkey(actual,ancestry,model,gene)
result$max_absolute_BH_q_difference <- max(abs(actual$analysis_q-source$adjusted),na.rm=TRUE)
write_json(result,"brain-comparison.json",auto_unbox=TRUE,pretty=TRUE,digits=16)
