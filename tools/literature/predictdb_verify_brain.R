# Independent reconciliation of the Java output, original SQLite rows, and paper tables.
suppressPackageStartupMessages({library(data.table);library(RSQLite);library(jsonlite)})
stopifnot(length(commandArgs(trailingOnly=TRUE))==1L)
setwd(commandArgs(trailingOnly=TRUE)[1])
list <- fread("all-models.tsv")
source <- rbindlist(lapply(seq_len(nrow(list)), function(i) {
    db <- dbConnect(SQLite(), paste0("file:", list$database[i], "?mode=ro"),flags=SQLITE_RO)
    on.exit(dbDisconnect(db))
    tab <- as.data.table(dbGetQuery(db, "SELECT gene,n_snps_in_model AS snps,[pred.perf.R2] AS r2,[pred.perf.pval] AS p,[pred.perf.qval] AS q FROM extra"))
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
                          stored=sum(stored_selected),stored_and_published=sum(stored_selected & published)),by=.(ancestry,model)]

fwrite(comparison,"paper-gene-comparison.tsv.gz",sep="\t",na="NA",compress="gzip")
controls <- fromJSON("paper-controls.json",simplifyVector=FALSE)
from_tables <- vapply(controls$published_counts,as.numeric,numeric(1))
by_model[, summary_table_genes := as.integer(from_tables[paste(ancestry,model)])]
stopifnot(!anyNA(by_model$summary_table_genes), nrow(by_model)==length(from_tables))
by_model[, summary_minus_gene_table := summary_table_genes-published]
fwrite(by_model,"paper-model-comparison.tsv",sep="\t")
counts_match <- by_model$published == by_model$summary_table_genes
level <- function(model) sub("-.*","",model)
eur <- comparison[ancestry=="EUR" & native_selected,.(genes=uniqueN(gene)),by=.(level=level(model))]
pub_eur <- comparison[ancestry=="EUR" & published,.(genes=uniqueN(gene)),by=.(level=level(model))]
published_fig <- fread(text=controls$figure_data[["Fig1B.csv"]])
published_fig[, genes:=SharedGenes+BestGeneR2+UniqueGenes]
fwrite(merge(merge(eur,pub_eur,by="level",suffixes=c("_native","_paper_table")),
             published_fig[,.(level=YAxis_Label,figure_genes=genes)],by="level",all=TRUE),"figure1b-comparison.tsv",sep="\t")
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
               matching_S4_S6_and_S7_S9_model_counts=sum(counts_match),model_counts_compared=nrow(by_model),
               native_decisions_match_independent_R_both_modes=TRUE,
               by_ancestry=summary,publication_metrics_by_ancestry=metric_comparison)
# The CLI emits manifest order. Compute the scalar independently using aligned keys.
actual <- fread("within-ancestry/results/models.tsv")
setkey(actual,ancestry,model,gene)
result$max_absolute_BH_q_difference <- max(abs(actual$analysis_q-source$adjusted),na.rm=TRUE)
write_json(result,"brain-comparison.json",auto_unbox=TRUE,pretty=TRUE,digits=16)
