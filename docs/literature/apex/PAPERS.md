# Skeletal-muscle cis-eQTLs in P212

Wilson et al. combined skeletal-muscle expression and genotype data from 296 FUSION and 706 GTEx v8 participants. They selected 20 and 40 PEER factors respectively, used a ±1 Mb cis window and a 1% minor allele frequency threshold, and tested autosomal biallelic variants. APEX supplied cohort-level associations, fixed-effect meta-analysis and stepwise signal selection at P ≤ 10⁻⁵. For each signal in a gene with multiple signals, Apex2R estimated associations after conditioning on the other selected variants. For single-signal genes the authors used marginal results. The paper gives neither the APEX release and command lines nor the Apex2R revision and conditioning-model setting. [Paper and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) · [Author data](https://doi.org/10.5281/zenodo.16647432) · [Apex2R original source](https://github.com/lin-lab/apex/tree/c8ff6b38b202919c34df41bc94809e96fee857ff/src/R)

A case-insensitive full-XML search included references and checked the recorded source hashes of all 250 papers. P212 contributed one use of APEX and one use of Apex2R. Four other papers used “apex” for geometry, anatomy, hierarchy or microscope slides. [Paragraphed source audit](SOURCE-ROLES.json)

## Published signals

The GRCh38 lead table contains 18,818 signals across 12,283 genes. Of these genes, 7,995 had one signal and 4,288 had between two and ten. Of the lead rows, 16,833 include both cohorts, 1,086 only FUSION, and 899 only GTEx. The GRCh37 lead table contains 65 fewer signals and 30 fewer genes. All its gene and signal-rank pairs appear in GRCh38. Three GRCh38 joint P values exceed the stepwise entry threshold and twelve are missing. The comparison retains those entries. [Publisher workbook, Tables S2–S4](https://ars.els-cdn.com/content/image/1-s2.0-S0002929725003593-mmc2.xlsx) · [Complete counts](STUDY-COMPARISON.json)

We scanned all 22 autosomes in each published GRCh38 archive, covering 136,138,979 marginal and 110,832,226 isolated-signal records. All 18,818 lead keys matched the workbook once in each archive with the same effect allele. Every single-signal archive record matched the joint beta and SE to floating-point precision. For multisignal genes the isolated archive included its own lead and left out the conditioned lead variants. Across all signals, 18,796 isolated betas matched the workbook to relative error ≤10⁻⁵, as did 9,341 standard errors. The other 22 betas had beta=0, SE=0 and P=1 in the isolated file. The original helper uses this numerical sentinel when a candidate fails its correlation or covariance check. The deposited values do not identify which condition triggered it in these 22 records. [Per-field comparisons and sentinel keys](STUDY-COMPARISON.json) · [Counts and source hashes by chromosome](STUDY-EXTRACTION.json)

Single-signal joint and marginal P values differ even where beta and SE agree. Evaluating the two-sided Student test on the printed beta and SE fits the joint series with 275, 682 and 957 degrees of freedom for FUSION-only, GTEx-only and pooled rows. Using one fewer degree of freedom fits the marginal series. All 1,119 finite single-cohort comparisons and 6,855 of 6,872 positive finite pooled joint comparisons agree within 0.001 natural-log P. These are empirical fits. The paper gives no command line establishing how those degrees of freedom were chosen. [Observed P-value differences](STUDY-SINGLE-SIGNAL.tsv)

## Figure 2 and SH3RF2

All three published lead variants ranked first in their own isolated signal. The full regional files contain 5,135 marginal rows and 5,134 rows for each isolated signal. Each isolated block omits exactly its two conditioning leads. GRCh38 5:146936469 A/G occurs in all three isolated blocks and is absent from the marginal release. Table S4 reports frequencies for expression-increasing alleles. At rs2097969 that allele is T, while the S2 and released summary-statistics effect allele is C. [Figure 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/#fig2) · [Workbook and released allele checks](STUDY-COMPARISON.json)

| Rank | Variant | Summary effect allele | Marginal P | Joint P in S2 | Isolated P |
|---:|---|---|---:|---:|---:|
| 1 | rs340057 | T | 6.95 × 10⁻⁷ | 8.13 × 10⁻⁶ | 8.47 × 10⁻⁶ |
| 2 | rs2097969 | C | 1.95 × 10⁻⁶ | 1.15 × 10⁻⁷ | 1.31 × 10⁻⁷ |
| 3 | rs4913059 | G | 1.83 × 10⁻⁴ | 2.07 × 10⁻⁶ | 2.13 × 10⁻⁶ |

## Restore and rerun

Restore the exact GCS generation and verify its SHA-256 from the manifest. Extract the ZIP into a new directory. It contains the original S2 and S3 text files, the publisher workbook, and byte-preserving subsets of both full archives covering all lead keys and the complete SH3RF2 region. Run the commands below from the repository root. The optional R diagnostic uses only base R. [GCS generation, member hashes and restore commands](STUDY-REFERENCES.json)

```sh
python3 tools/literature/apex/study_compare.py restored/sources restored/selected comparison.json --single-export singles.tsv
Rscript --vanilla tools/literature/apex/study_single_signal.R singles.tsv df-check.tsv
```

To re-extract from both original GRCh38 archives, download the two tarballs and the GRCh38 lead table named in the extraction receipt into a source directory. Run `python3 tools/literature/apex/study_extract.py sources new-selected`. The script checks both published MD5 values before decompression.

**Individual-level replay remains unavailable.** The public deposit supplies result tables. Exact replay requires the original cohort-specific genotype, expression and covariate inputs, or the corresponding APEX score and genotype-covariance stores plus study settings. The GEUVADIS comparisons use independent public lymphoblastoid-cell expression measured in 445 donors. [Study data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) · [Independent software validation](GEUVADIS.md)
