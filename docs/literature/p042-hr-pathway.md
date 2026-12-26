# P042 breast cancer study · HR pathway counts and published BRCA entries

The [Nature paper](https://doi.org/10.1038/s41586-025-09812-3) describes whole-genome analysis with CancerVision. These two Java 21 commands start with already annotated data. **CancerVision execution and HRD prediction remain unavailable.** Obtain matched inputs and scores from an authorized source or skip the affected analysis. Do not substitute zero for missing evidence. These are research audits with no clinical interpretation.

## Reproduce a small example

From the repository root, set `JAR` to the executable OmicsMatic JAR. The fixture needs only Python 3. It generates 13 synthetic cases, including one score exactly at the threshold and one just above it.

```sh
python3 tools/literature/p042_hr_pathway/fixture.py generated
java -jar "$JAR" p042-somatic-qc hr-pathway --scores generated/scores.tsv --pairs generated/pairs.tsv --out counts --no-config --no-log
```

Expect 13 rows in `samples.tsv`, 123 in `calls.tsv` and 10 in `genes.tsv`. Inspect `WARNINGS.md` first. With real inputs, keep the entire output private, including small strata, identifiers, file hashes and logs.

## Analyze supplied homologous recombination (HR) pathway calls

Supply UTF-8 tab-separated files in the following column order. Match tumors by ID. Each ID must occur once in each table. Paths may be relative to the pairs table. Supply all eight annotated VCFs and disjoint, inclusive allele-specific segments per tumor. Verify the tumor–normal pairing and genome assembly yourself.

```text
tumor_id	prop	pam50
```

`prop` is the reported homologous recombination deficiency (HRD) probability in [0,1]. Use the original precision. Preserve subtype labels such as `LumA` and the literal `NA`.

```text
tumor_id	segments	snv	ind	fsn	tsb	cnv	pm	delly	melt
```

| Input | Required study conventions |
| --- | --- |
| segments | Include `#CHROM`, `start_pos`, `end_pos`, `majCN`, `minCN`. Integer major copy number must be at least the nonnegative minor copy number. Chromosome names must match exactly. |
| snv, ind | Somatic substitutions and indels. `CSQ` fields 2, 3 and 4 are consequence, impact and symbol. |
| fsn, tsb, delly | Two somatic structural files and the germline DELLY file. Use field 2 of `CSQ1` and `CSQ2`, `SVTYPE`, and either `POS2` for BND or `END` otherwise. DUP requires both symbols to agree. |
| cnv | Somatic `SYMBOL` and `GVM`. The script labels non-AMP records BIDEL. Confirm this convention before use. |
| pm | Germline point calls. Retain matches to lowercase `pathogenic` within `G_ACMG_class`, `HIGH` in impact, or `Pathogenic` or `Likely_pathogenic` in CSQ field 113. These are case-sensitive string tests. |
| melt | Germline mobile elements use `CSQte` and `SVTYPE`. |

**Check the annotations before interpreting counts.** The [study script](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_2/mutations_in_HR_pathway.R#L1-L218) assumes particular INFO fields. It requires trailing semicolons, matches tags even inside longer names, and indexes pipe fields across the entire value without splitting transcripts. A standard VCF alone may lack those annotations. The first five files require literal PASS. The three germline files assume upstream filtering. Upstream-gene and intronic point calls are omitted, with a splice-region exception for intronic calls outside MELT.

- `inputs.tsv` records the hashes. `events.tsv` shows each retained endpoint. Minor copy number zero marks loss of heterozygosity (LOH). Uncovered positions remain untagged. **Both breakpoints use the first chromosome, even for BND.** Check cross-chromosome events and coverage before relying on LOH.
- `calls.tsv` collapses distinct event types in source order per tumor, source and gene. A BIDEL anywhere in that group excludes the group from the figure counts. The panel comprises BRCA1, BRCA2, ATM, BARD1, BRIP1, CHEK2, NBN, PALB2, RAD51, RAD51B, RAD51C and RAD51D.
- `samples.tsv` reports germline and somatic categories independently in score-table order. Among eligible LOH groups, BRCA1 takes precedence over BRCA2, then Others. NA means no qualifying group. `subtype.tsv` excludes Normal and NA from its denominator.
- `genes.tsv` counts HRD-positive tumors by source, gene and type. A qualifying germline event excludes **all** somatic genes for that tumor from this table. Multiple genes can count. The first matching class in BND, DUP, INV, DEL, PM wins for the collapsed group. Unmatched labels such as `INS wLOH` remain unchanged.

**Threshold warning.** The [Figure 2D/E code](https://github.com/RyulKim-Inocras/breast_cancer/blob/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_2/mutations_in_HR_pathway.R#L225-L283) uses `prop > 0.20`. [Supplementary Figure 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM1_ESM.docx) includes equality. Java follows the strict threshold with exact decimal input. Extremely precise values just above 0.20 can round to equality in R. Review boundary cases. This command computes tables only.

## Audit the published germline BRCA subset

Obtain the [original workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/41586_2025_9812_MOESM3_ESM.xlsx) for [PMC12851938, version 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC12851938/). Keep the original bytes. A resaved workbook fails the SHA-256 check.

```sh
java -jar "$JAR" p042-somatic-qc brca --workbook 41586_2025_9812_MOESM3_ESM.xlsx --out selected --no-config --no-log
```

This joins ST2 rows 4–91 to ST12 rows 5–1368 by ID for the published PAM50 and IntClust labels. It checks the supplied scores, preserves blank annotations separately from Unknown and NA, and counts alleles by chromosome, position, reference and alternate bases. `rows.tsv` preserves the original row numbers. `summary.tsv` and `cross.tsv` tabulate gene, consequence, ClinVar, PAM50 and IntClust individually and in pairs.

| Selected subset | Records | Unique IDs | Distinct alleles |
| --- | ---: | ---: | ---: |
| BRCA1 | 27 | 23 | 15 |
| BRCA2 | 61 | 58 | 36 |
| Total | 88 | 81 | 51 |

**Do not estimate prevalence from ST2.** The authors selected carriers with BRCA LOH and no additional HRD-gene mutations. The underlying selection evidence is unavailable in this workbook. These are the reported annotations, with five blank ClinVar fields, one literal Unknown and two blank protein annotations. This audit cannot reproduce the full Figure 2 cohort or reclassify variants.

## Handle errors and verify the implementation

**SKIP3** means a prerequisite is missing. Restore the indicated files or omit the analysis. **FAIL2** means the inputs or options need correction. Check the workbook hash, ID sets, probability units, segment bounds and VCF schema. Read standard error and, when produced, `WARNINGS.md` and `analysis-status.json`. Start again with a new output directory. Incomplete paired inputs stop the analysis even where the original script tolerates a failed read.

The [verification report](p042-hr-pathway.json) records the package versions, checksums and scope. To repeat the independent tests, provide the [pinned original R file](https://raw.githubusercontent.com/RyulKim-Inocras/breast_cancer/ff4d27a3d5f78dae7ffa6587943a315dce12d6fe/Figure_2/mutations_in_HR_pathway.R) and unmodified workbook. Install openpyxl and R packages GenomicRanges, tibble, readr, tidyr, stringr and dplyr in an isolated environment. Run from the checkout with absolute executable paths and a fresh private directory.

```sh
python3 -B tools/literature/p042_hr_pathway/check.py --java "$JAVA_HOME/bin/java" --jar "$JAR" --rscript "$(command -v Rscript)" --source mutations_in_HR_pathway.R --workbook 41586_2025_9812_MOESM3_ESM.xlsx --work private-check
```

The verifier checks the digests before evaluating R, relocates input directories and compares the original pre-plot expressions on generated data. The workbook uses a separate openpyxl reader. Keep only the aggregate comparison for sharing. Remove temporary copies and private test outputs after verification.
