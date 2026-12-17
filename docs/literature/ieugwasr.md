# Local GWAS linkage disequilibrium with ieugwasr

**Before interpreting results**, check the reference assembly, ancestry, allele orientation and founder definitions. Read `analysis-status.json` and `WARNINGS.md`. SKIP3 means a file or executable is missing. Supply the requested input, or skip the analysis if installation is prohibited. FAIL2 means validation or execution failed. Correct the reported problem and use a fresh output directory. Neither failure publishes partial result tables.

[P177](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/) lists ieugwasr and plinkbinr and describes target-population clumping after combining association evidence. It does not identify the functions, version, precise panel or window. These commands implement local operations checked against the [ieugwasr 1.0.0 clumping source](https://github.com/MRCIEU/ieugwasr/blob/127d1ea5a6ead6fa6c037dcc44ec77d39f952f21/R/ld_clump.R) and [matrix source](https://github.com/MRCIEU/ieugwasr/blob/127d1ea5a6ead6fa6c037dcc44ec77d39f952f21/R/ld_matrix.R). The matrix calculation is an additional package capability. Neither command contacts OpenGWAS. See [TEMR study analysis](temr/PAPERS.md) for the limits of attribution.

## Signed correlations in Java

```
java -jar omicsmatic-<version>.jar ieugwasr matrix --input ids.tsv --bfile reference --out ld
```

Supply a text file with the header `rsid` followed by one exact BIM ID per line. Supply the prefix of a PLINK 1 SNP-major BED file and matching six-field BIM and FAM files. This command uses human diploid autosomes 1–22. The [PLINK signed matrix](https://www.cog-genomics.org/plink/1.9/ld#r) measures correlations of allele counts. The Java implementation reads packed A1 calls, includes samples whose two FAM parents are both 0, and removes missing calls separately for each pair. Restrict the request to the region of interest. Output size and computation grow quadratically with the number of selected variants.

* `matrix.tsv` uses BIM order and `ID_A1_A2` labels. Use `--labels id` for plain IDs. Match A1 and A2 in `variants.tsv` to the effect allele before interpreting the sign. That table also reports the number of called founders per variant.
* `requests.tsv` reports missing IDs and repeated requests. Duplicate requests select one record. The command rejects ambiguous BIM matches and label collisions.
* Constant dosages and insufficient pairwise overlap produce `NaN`. Inspect the genotypes before deciding whether to exclude such variants. Zero would imply measured absence of correlation.
* Java retains full precision and preserves literal IDs and allele text. The original PLINK text has finite precision and the R import can convert numeric-looking IDs or an entire column of T values. Review such labels explicitly. The comparison below uses unambiguous reference labels.

## Local clumping with PLINK 1.9

```
java -jar omicsmatic-<version>.jar ieugwasr clump --input associations.tsv --bfile reference --plink /path/to/plink --kb 10000 --r2 0.01 --p1 1 --out leads
```

Use a trusted local PLINK 1.9. [plinkbinr locate](plinkbinr.md) can identify the executable in an existing R library. Inspect the reported path and checksum before use. [PLINK clumping](https://www.cog-genomics.org/plink/1.9/postproc#clump) uses haplotype-based LD. Squaring the signed correlation matrix can yield different lead sets.

The input is a tab-separated table with `rsid`, `pval`, optional `id` and optional extra columns. Supply ordinary P-values from 0 to 1. Keep the original summary data. Do not supply transformed significance values as P-values. The example explicitly selects both thresholds and the window. Defaults follow the package code with 10,000 kb, r² of 0.001 and P1 of 0.99. Review the actual P-values around thresholds or ties because R and Java can format floating-point inputs differently.

* `--mode grouped` follows ld_clump. It processes id groups in first appearance order. If id is absent, the single group is named 1 for reproducibility where R chooses a random name. If pval is absent, p is copied, otherwise every row receives P1 and a warning. Supply explicit pval for meaningful ranking.
* **A one-row group bypasses PLINK.** It survives even when absent from the panel or above P1. Review `groups.tsv` before using any leads. Java checks the required files even for all-singleton inputs. Choose `--mode local` to call ld_clump_local once on all rows, ignoring groups and requiring pval.
* `retained.tsv` and `excluded.tsv` preserve the rows within each group. Selection follows ID membership, so a repeated selected ID can have multiple rows. Absence, significance and LD can all produce exclusions. If PLINK produces no .clumped file, the source read fails. Java reports FAIL2 without claiming a successful empty analysis. Inspect thresholds and overlap before retrying.

## Public reference comparison

[verify.py](ieugwasr/verify.py) compares both matrix label modes and ordered clumping IDs to the original R functions with PLINK 1.90b6.10 from [plinkbinr](plinkbinr.md) on Windows. The synthetic family example covers founders, duplicate requests, absent variants, grouped singleton behavior and undefined entries. The [public MCHC benchmark](temr/MCHC-BENCHMARK.md) uses 29,950 associations ranked by combined unsigned Z. The [ranking script](../../tools/literature/temr/mchc_ranks.R) encodes rank divided by 29,951 to preserve ordering under extreme significance. Those surrogate values are only for selection with P1 set to 1. They have no inferential interpretation.

| 1000 Genomes reference | Leads at 250 kb | Leads at 10,000 kb | Undefined entries per 248 × 248 matrix |
| --- | ---: | ---: | ---: |
| East Asian | 1,461 | 1,334 | 5,335 |
| African | 511 | 414 | 0 |
| Admixed American | 284 | 186 | 0 |

All six ordered lists agreed at r² of 0.01. Of the first 256 ranked variants, 248 matched each BIM. The verifier reverses the request and appends an absent ID to test matching. Both label modes on three panels plus the eight-variant fixture checked 369,152 matrix entries in total. The maximum absolute difference was below 0.0000005. These public comparisons use documented reference choices. The original instruments and exact P177 settings remain unknown.

To repeat, put the two linked R files in one folder, install R with magrittr and dplyr, and use Python 3.11 or newer. The verifier checks both source hashes. For the public panel comparison, add `--mchc public-gwas-and-1kg.zip` with the [verified archive](temr/MCHC-REFERENCES.json). Without it the family example runs alone.

```
python docs/literature/ieugwasr/verify.py --source R-files --jar omicsmatic-<version>.jar --plink /path/to/plink --out comparison.json
```
