# Omics and GWAS tools in 250 papers

[Check duplicate samples within ADC](../adc-duplicates.md) using P130’s visit and missingness rules. Review the two ID transformations before renaming samples. **Never use the 01b output as a PLINK removal list.**

[Review KING matches across cohorts](../king-cohorts.md) with the native Java selector or a private KING 2.2.7 installation. For P130 compare the second-ID export with confirmed overlap before excluding records.

[Calibrate six polygenic scores](../prs-calibration.md) using the supplied ancestry PCs for P191. The command reads raw score sums, fits a mean and variance for each participant and summarizes observed prevalence by decile.

[Check X and Y calls in Java](../plink-sexcheck.md) on a screened genotyping panel. P203 uses Y counts. SPARK combines flagged samples with heterozygosity outliers. Check the original sample roster before applying any exclusions.

[Fit PC-AiR in Java](../pcair-native.md) for cohorts with relatives. Use KING estimates or a supplied matrix, check which samples define the axes and review projection coverage.

[Fit genetic principal components in Java](../plink-genetic-pca.md) with separate frequency and fitting samples. Check the weights and projection policy. For P191, [fit approximate PCs with an explicit seed](../plink-approx-pca.md) and check the residuals.

[Draw stacked bars and total counts](../ggplot2/BARS.md) in Java. P073 Figure 3a and its workbook give different totals. Choose the source explicitly.

[Annotate P032 gene results](../gtf-import.md) using the exact GENCODE release. Check unmatched keys and multiple matches before aggregating.

[Apply imputed-panel QC to REGENIE](../regenie-qc.md) for R038, R040 or P250. Check the sample roster, marker IDs and the source of each INFO score.

[Test dominant and recessive inheritance](../regenie-nonadditive.md) with REGENIE step-2 predictions. Check ALLELE1, expected homozygote counts and sparse Firth diagnostics.

[Test imputed BGEN probabilities](../regenie-bgen.md) with matched REGENIE predictions. Check allele order, Oxford sample IDs and INFO. Review the 2.2.4 sex assignment warning before comparing historical results.

[Run single-variant tests on chromosome X](../regenie-x.md) with REGENIE predictions for quantitative or binary traits. Check FAM sex, genome build, dosage compensation and chromosome 23 predictions before interpreting the results.

[Fit conditional cell-type regressions](../ldsc-seg.md) for prepared LD scores as in P150 and P162. Check SNP order, shared baseline annotations and each control set before interpreting the positive-tail tests.

[Select variable genes and integration features](../seurat-groups/features.md) for Seurat workflows in P010, P031, P093 and P096. Use the optional R trend for comparisons at close rank boundaries.

[Audit rounded percentages and Fisher tests](../frequency-audit.md) from R006 or an aggregate table. Confirm the INFL3 and IFNL3 labels before comparison.

Explore transformed samples with [DESeq2 sample PCA](../deseq2-pca.md). P032 used the operation after batch adjustment on chromatin peaks.

[Transform count data with DESeq2 regularized log](../deseq2-rlog.md) for exploratory analysis. See P013, P046, P049 and P220 for the reported uses.

[Explore native limma batch adjustment](../limma-batch.md) for log RNA and protein measurements, with a paired-donor example from P046.

This edition covers 23 December 2023 through 23 December 2026. It includes 63 Nature, 102 Nature Genetics and 85 American Journal of Human Genetics papers. Each has a distinct PMID, PMCID and DOI.

[Paper list](papers.tsv) · [Tool uses and sources](tool-uses.tsv) · [Implementation status](implementation-status.tsv) · [Supplementary versions](version-evidence.tsv) · [Tool guides](../toolbox-handover.md)

**Read `skipped.tsv` and `WARNINGS.md` first.** The search reports 11 missing tools, eight needing review and three excluded by the user. These affect 66 records in 53 papers. Follow the `next_step` instructions in `tools.tsv`. If a required installation, license or input is unavailable, skip that analysis. Keep private licenses and credentials out of the repository.

[Filter genes and combine technical replicates](../edger-filter.md) in Java. Choose edgeR filtering or a study threshold for P104, P182, P183, P212 or P237. Review the input groups and library sizes first.

[Add pooled METAL frequencies to APEX signals](../apex/FREQUENCIES.md) for P212. Choose gene-specific or shared markers and check the reported allele before using a frequency.

[Calculate a GWAS effect difference within each cohort](../metal-contrast.md) for P107, then combine the differences with inverse-variance weights. Check the effect allele and unmatched strata before interpreting the pooled result.

[Compare sample networks and plot distances](../snf.md) for P195. The public boundary scores support one layer. Fusion requires additional matched inputs.

[Compare paired genotypes](../bcftools-concordance.md) with BCFtools and HTSlib 1.9. Review shared records, the sample roster and SNP and indel discordance. Keep verbose reports private.

[Sort and index lifted array VCFs](../array-sort.md) with Java. Use the mapped directory, inspect the target contigs per file and review the original assembly warnings before checking concordance.

[Compare HDAC3 protein measurements](../ibaq-sensitivity.md) with pooled and Welch tests. Check which decisions depend on missing-value imputation. The licensed MaxQuant search remains skipped.

[Convert UK Biobank array VCFs to GRCh38](../array-liftover.md) with the historical CrossMap 0.2.7 rules. Review changed reference alleles, strand and rejected markers before calculating concordance.

[Check all four LIANA+ objective terms](../causal-fit.md) for each R046 solver seed. The original Gurobi analysis requires a private license and the missing study weights.

[Compare brain QTLs with GWAS signals](../brain-coloc.md) per probe. For P183, review the quantitative sample-size rule and distinguish gene counts from trait-specific loci.

[Select and refit regional GWAS leads](../joint-leads.md) with SuSiE and joint regression. R010 publishes refitted coefficients. Keep the initial decisions separate.

Review [seven Genomic SEM uses](../genetic-parallel/study-uses.md). [Run genetic parallel analysis](../genetic-parallel.md) before choosing a model. P150 used factor eigenvalues. Supply both standardized LDSC matrices and review the crossing rules.

[Test enrichment and effect direction](../binomial-enrichment.md) with exact binomial probabilities. Review the P144 correction mismatch and the P126 concordance denominator.

[Trace two-stage MR and colocalization](../mr-replication.md) for R053. Check how broad replication groups map to fine cell types and review the published count discrepancy.

[Compare germline genotype counts and ranked signature groups](../genotype-comparison.md) for P042. Report carrier and allele frequencies separately.

[Review deCODE and Sanger QC](../cohort-qc.md) for R047. Check the center before applying the 95% proper pairing threshold.

[Apply frequency filters before LD pruning](../plink-maf-prune.md) for R047, R009 and P116. Verify the reference cohort and pair order.

[Compare recurrent gene frequencies](../aml-comparison.md) and review R006 Tables 1 and 7. Check the unresolved FLT3 count and Figure 1c denominator.

[Convert PLINK arrays to VCF](../plink-vcf.md) for R036 and R047. Check the sample labels, allele source and sex chromosome warnings.

[Prepare effect-aligned LD for SuSiE](../meta-ld.md) from a shared set of study variants and explicit reference groups. Check the P200 sensitivity assumptions and signed Z discrepancies.

[Clump significant hits first](../gwas-groups.md) for P200 and report second-stage hits only outside occupied regions. Inspect unsupported signals and panel differences.

[Select regional leads and merge loci](../plink-leads.md) for P023, P035, P097, P120 and P162. Inspect the reported P035 membership and P097 sentinel differences before comparing locus counts.

For P097, [test age and sex, prepare ranked protein traits or search for conditional associations](../plink-quantitative.md). Check missing samples, the normalization convention and the stopping decision.

For P224, P150 and R039, [fit autosomal PLINK association models in Java](../plink-strata.md). Check group assignment, allele order and per-model sample counts. Inspect failed fits before interpreting results.

For P090, P154 and R044, [test binary gene burdens with matched LOCO predictions](../regenie-bt-burden.md). Check the frequency population, minimum count, Firth mode and the genes included in each adjustment.

For quantitative gene tests, [use REGENIE predictions in Java](../regenie-burden.md). The controlled comparisons include burden masks and synonymous controls prepared with the [R010 workflow](../metabolite-masks.md).

For P207, [combine the burden tests with SBAT](../regenie-sbat.md). The native quantitative RGC workflow also reports GENE_P, both directional fits and the retained masks.

For P154 and P207, [test quantitative gene masks with SKAT, SKAT-O and ACAT-V](../regenie-vc.md). Review individual site weights and the effective column count after ultra-rare collapse.

## Find an analysis

Use a fresh output directory for each search. Replace `omicsmatic.jar` with the executable JAR path. Searches run offline and do not start the listed software.

```sh
java -jar omicsmatic.jar omics-catalog search --out catalog --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper R053 --out cardiovascular --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --paper PMC12256824 --id coloc --release 5.2.3 --out coloc --no-config --no-log
java -jar omicsmatic.jar omics-catalog search --snapshot 20261221 --paper P172 --out max-study --no-config --no-log
```

The catalog links 4,352 uses to 3,940 distinct paper–tool pairs and 1,043 labels. A single tool can have several roles in a study. The 928 labels with a tested operation include 526 native Java subsets and 402 adapters. They occur in 4,039 records. Check the supported operation, software version and required inputs before treating a study workflow as reproducible. The remaining 93 labels outside the tested and skipped groups cover 63 external annotations, 23 aliases, two existing lookups, four runtimes and one existing adapter.

A blank version means the source did not identify a release. Eight of the 158 supplementary version citations differ from the main entry. Review both sources before choosing a version. For SKIP3 restore the catalog files. For FAIL2 check the options or malformed data and retry with a fresh output path.

## PheWAS association testing

[Fit covariate-adjusted models in Java](../phewas-association.md) using prepared phenotypes, scores or genotypes. P090 and P235 report related analyses. Check the original study thresholds separately from the package’s default decisions.

## What changed

[Ray et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12256824/) joined the catalog as R053. The study analyzes single-cell expression and cardiovascular GWAS data. Its ten entries distinguish the following operations.

| Tool or runtime | Use and scope |
| --- | --- |
| TwoSampleMR 0.6.8 and R | The authors used clumping for replication instruments, harmonized alleles and selected a Wald ratio or inverse-variance weighting by instrument count. The paper identifies the discovery package version. It gives no separate clumping or R release. |
| coloc 5.2.3 | The single-instrument analysis used `coloc.abf`. For multiple instruments the authors used `coloc.susie` and the maximum posterior probability for a shared signal across credible sets. |
| DeepPheWAS | The authors assigned UK Biobank phenotypes using hospital and death records. [Assign unrestricted phenotypes](../deepphewas.md) on prepared records. Check the distinction between package matches and source records. Skip replication without authorized data and the study definitions. |
| Seurat 5.1.0 and UMAP | The authors integrated single-cell data from 15 carotid plaques and visualized the cells in two dimensions. [Figure S3](https://pmc-oa-opendata.s3.amazonaws.com/PMC12256824.1/mmc1.pdf#page=4) reports UMAP without a separate release. |
| ZEISS ZEN 3.3 | **Skip acquisition and processing** without compatible equipment and a user-supplied licensed installation. The study used a ZEISS LSM 980 microscope. |
| LocusZoom | Figure 4A displays regional associations for monocyte LIPA expression and two cardiovascular outcomes. |

P172 was published on 22 December 2023 and falls outside the current window. Its 11 observations remain searchable in the [December 21 catalog](../catalog-20261221/README.md). The 249 retained papers keep all 4,328 of their uses and all 158 supplementary version citations. Select `--snapshot 20261221`, `20261220` or `20261215` to query prior editions.

For [P195](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639096/), a new SNFtool entry records how the authors combined four networks of medulloblastoma samples before the previously cataloged UMAP step. The authors give the fusion parameters but no SNFtool version. See [the Java workflow](../snf.md).

[P032](https://pmc.ncbi.nlm.nih.gov/articles/PMC11754113/) reports pathfindR 1.6.4 for enrichment of KEGG, Reactome and GO-BP sets in the bulk RNA-seq analysis. This step is distinct from the existing clusterProfiler entry. [Run the supported pathfindR steps](../pathfindr.md) on prepared inputs. Check the minimum gene set sizes of 5 and 10 in [the authors’ script 06](https://zenodo.org/records/13924126). Table S12 covers KEGG only. It cannot verify results for the other two collections.

[P032 analysis scripts](https://zenodo.org/records/13924126) document twelve additional roles. The records include the two calls to enrichplot in script 10 and the label parsing step with stringr in script 02. [See the supported operations](../gseaplot.md) and the missing inputs required for the published curves. The DESeq2 and rtracklayer records describe additional roles for the same paper. They have no inferred software versions.

## Reproduce the review

[Review decisions and hashes](review.json) identify the four R053 source files, nine article paragraph links and one PDF page link. The fifth source file, `P195.xml`, contains the SNF clustering methods in body paragraphs 15–17 (document paragraphs 20–22). The open-source pipeline is mentioned in the article's availability statement. This alone does not establish a separate execution of the repository. The sixth source file, `P032.xml`, locates the pathfindR release and gene sets in body paragraph 53 (document paragraph 55). The P086 correction and the limits of the [DESeq2 validation](../deseq2-vst.md) still apply.

Run `python tools/literature/roll_catalog.py --edition 20261223` from the repository root to reconstruct and verify the tables. For source checks, install `pypdf==6.12.0` where permitted, save the versioned files under the names listed in `review.json` and add `--sources DIRECTORY`. The checker verifies all seven file checksums, the R053 paragraph and page references and the seven cited R scripts inside `P032-scripts.zip`. Save the Zenodo file `Statistical_analyses.zip` under this local name. Run `python docs/literature/omics-catalog/verify.py --jar PATH --out check.json` with a new destination to check the packaged resources and searches across all four editions.
