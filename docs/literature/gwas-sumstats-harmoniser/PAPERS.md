# GWAS Catalog strand harmonisation in the published multiple sclerosis studies

The fixed collection of 250 articles contains one explicit attribution. Fujimoto and colleagues (P123, *Nature Genetics*) converted hg38 inputs to hg19 with UCSC LiftOver and assessed the consensus strand among genome-wide nonpalindromic variants before meta-analysis. They cite the procedure implemented in the GWAS Catalog harmoniser. Their methods leave the executable, release, vote threshold and individual cohort votes unspecified. Separate meta-analysis criteria required MAF above 0.5%, imputation R² above 0.7 and representation in at least two datasets. [Article methods and Table 1](https://doi.org/10.1038/s41588-026-02741-5) · [Frozen 250-article audit](SOURCE-ROLES.json)

## What the public study release allows us to check

The authors’ hum0197.v31 archive contains four hg19 post-meta-analysis tables. They give coordinates, effect and other alleles, beta, standard error, Z, odds ratio and P value. The Japanese table also gives pooled, case and control effect-allele frequencies. These results support an independent allele check after meta-analysis. Reconstructing the original preparation would require the cohort-level inputs, authors’ exact references and vote records. [Author archive](https://humandbs.dbcls.jp/files/hum0197/hum0197.v31.MS-gwas.v1.zip) · [Public release metadata](https://humandbs.dbcls.jp/en/research/hum0197/v31)

We compared every released row with the 1000 Genomes Phase 3 v5c GRCh37 site-only VCF at the same one-based position. Single-base, nonpalindromic pairs contributed one vote when exactly one ALT allele fit the submitted pair in either orientation. Every such vote was forward and the submitted effect allele already equaled ALT. The totals count records across analyses. An association can occur in both an ancestry-specific analysis and the cross-population meta-analysis. [Genome-wide results and chromosome counts](STUDY-GENOMEWIDE.json) · [Reference VCF](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/)

| Released analysis | All association rows | Informative nonpalindromic | Palindromic, unique match | Executable panel | Published leads matched |
| --- | ---: | ---: | ---: | ---: | ---: |
| Japanese | 8,858,017 | 6,741,113 | 1,222,279 | 1,235 | 2/2 |
| European | 9,970,295 | 8,285,926 | 1,511,509 | 1,405 | 153/153 |
| African | 12,996,649 | 10,948,124 | 2,012,486 | 1,160 | 2/2 |
| Cross-population | 19,056,190 | 15,724,843 | 2,888,145 | 1,408 | 156/156 |
| Total | 50,881,151 | 41,700,006 | 7,634,419 | 5,208 | 313/313 |

Across the four tables, 852,715 single-base records lacked a reference position, 58,374 had incompatible alleles and 3,745 had multiple compatible reference alleles. Another 631,892 Japanese records fell outside the single-base vote. The genome-wide totals quantify coverage of this particular site-only reference. A missing or ambiguous match requires review of assembly, normalization and variant coverage before reuse. [Classification rules and full scan](../../../tools/literature/gwas-sumstats-harmoniser/study_genomewide.py)

## Published effects and intervals

We matched article Table 1 and Supplementary Tables 2–4 by hg19 coordinate and unordered allele pair. All 313 released effects use the published A2 allele. Every released odds ratio agreed with its displayed value within 0.0051, and all 626 published confidence limits agreed within 0.0055 with two-sided 95% Wald intervals calculated from the rounded released beta and standard error. The 311 supplementary P values agreed within 2.0 × 10⁻¹⁶ relative difference. The two Japanese article P values agreed within 0.72% relative difference. [Supplementary tables](https://pmc-oa-opendata.s3.amazonaws.com/PMC13553293.1/41588_2026_2741_MOESM3_ESM.xlsx) · [Effect, P value and interval comparisons](STUDY-LEADS.json)

| Japanese lead | Exact hg19 REF → ALT | Article OR | Released OR | Released case / control ALT frequencies | Article case / control |
| --- | --- | ---: | ---: | --- | --- |
| rs80079921 | 6:32371887 G → GA | 2.71 | 2.7126 | 0.16930 / 0.07473 | 0.169 / 0.075 |
| rs2199759 | 11:127543772 A → T | 1.58 | 1.5845 | 0.16359 / 0.11249 | 0.164 / 0.112 |

Both published variants match the precise REF/ALT representation in the indexed GRCh37 VCF. Its two ID fields contain `.`. The article supplies the rsIDs. A separate packaged run verified all 15 expected fields per lead with the native and original implementations. The insertion retained code 10, and the A/T SNP retained code 5 under the genome-wide forward policy. The insertion is the only indel among the 313 published leads. [Two-lead source and executable comparison](STUDY-JAPANESE-PAIR.json)

## Executable validation and exclusions

For each cohort we selected the first eligible single-base record per chromosome, 10-Mb bin and allele class, plus the matched single-base published leads. The 5,208-row panel and its 2,450 distinct VCF records cover positive matches and all observed single-base exclusion classes. We used the forward palindrome policy derived from every informative row at the v1.1.12 default threshold of 0.99. The four deliberately stratified panels also each gave a forward fraction of 1.0. [Upstream v1.1.12](https://github.com/gwas-catalog/sumstats-harmoniser/tree/9151eef7e99cba7b30393ba98a2b0781979e3876)

Native Java and the original v1.1.12 strand-count and harmonisation programs agreed on every code, count, tested effect field, input identity and missing value. Independent comparison found 1,488 forward matches (code 10), 1,252 forward-assumed palindromic matches (code 5) and 2,468 unresolved rows (code 15). P values and standard errors were available on all 5,208 rows. The two programs masked harmonised effects on unresolved rows. Among the 2,740 accepted rows, 611 Japanese records supplied EAF. The other three releases omit EAF. Native and original output also preserved the upstream handling of three reported zero betas and three zero Z scores by writing the smallest positive normal double. [Row and field denominators](STUDY-COMPARISON.json)

**Review unresolved records before pooling effects.** The stratified sample deliberately enriches rare exclusions, so use the whole-release table for prevalence. Reverse-strand and swapped effects had no eligible examples in these released full-study rows. Independent controls using measured human genotype counts cover those transformations. [Independent allele and effect controls](ALLELES.md)

## Reproduce the public-data checks

The four source objects total 2,617,219,298 bytes. The inventory records immutable generations, original addresses, sizes, SHA-256 and GCS CRC32C. Each archived generation passed a complete byte readback. Restore with an account that can read the project reference bucket. The indexed references, Python 3.9+, HTSlib `bgzip` and `tabix`, Java, the packaged CLI and a verified original v1.1.12 runtime are needed for the complete replay. The full scan uses four CPU workers by default. [Reference inventory](STUDY-REFERENCES.json) · [Original runtime installation and dependencies](ORIGINAL.md)

```sh
study_tools=tools/literature/gwas-sumstats-harmoniser
study_docs=docs/literature/gwas-sumstats-harmoniser
python3 "$study_tools/study_references.py" --refs refs --restore "$study_docs/STUDY-REFERENCES.json"
python3 "$study_tools/study_genomewide.py" --refs refs --out empirical --workers 4
bgzip -c empirical/panel-reference.vcf > empirical/panel-reference.vcf.gz
tabix -p vcf empirical/panel-reference.vcf.gz
python3 "$study_tools/study_compare.py" --panel empirical --native native --jar "$jar"
mkdir original
for group in Japanese European African CrossPop; do
  java -jar "$jar" gwas-sumstats-harmoniser original --stage aligned \
    --sumstats "empirical/$group.tsv" --reference empirical/panel-reference.vcf.gz \
    --source "$runtime/source" --python "$runtime/python/bin/python" \
    --threshold 0.99 --palin-mode forward --out "original/$group"
done
python3 "$study_tools/study_compare.py" --panel empirical --native native --original original --out STUDY-COMPARISON.json
python3 "$study_tools/study_leads.py" --refs refs --panel empirical --out STUDY-LEADS.json
```

Set `jar` to the packaged OmicsMatic JAR and `runtime` to the directory created by the upstream installer. Start with fresh output directories. The aligned upstream stage accepts the study’s existing hg19 coordinates. The complete original Nextflow qualification uses its GRCh38 reference. [Upstream workflow qualification](ORIGINAL.md)

```sh
python3 "$study_tools/study_japanese_pair.py" --prepare --refs refs --panel JapanesePair
java -jar "$jar" gwas-sumstats-harmoniser harmonise --sumstats JapanesePair/japanese-leads.tsv \
  --reference JapanesePair/japanese-leads.vcf.gz --palin-mode forward --out JapanesePair/native
java -jar "$jar" gwas-sumstats-harmoniser original --stage aligned --sumstats JapanesePair/japanese-leads.tsv \
  --reference JapanesePair/japanese-leads.vcf.gz --palin-mode forward --threshold 0.99 \
  --source "$runtime/source" --python "$runtime/python/bin/python" --out JapanesePair/original
python3 "$study_tools/study_japanese_pair.py" --panel JapanesePair --native JapanesePair/native \
  --original JapanesePair/original --out STUDY-JAPANESE-PAIR.json
```
