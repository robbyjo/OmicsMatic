# Conditional cell-type LD score regression

Use `ldsc-tools h2-cts` to test whether a target annotation has a **positive coefficient conditional on its controls and a shared baseline**. For each target Java fits a separate stratified regression with a block jackknife. All models use the same prepared SNPs. Keep the full prespecified family for multiplicity correction.

**Before running**, verify ancestry, genome build, SNP order, exclusions, weight scores, reference counts and the complete baseline. The input is an aligned table of precomputed LD scores. This command does not select genes, construct annotation windows, calculate LD, merge chromosome files, align alleles or infer missing values. Native execution requires only the packaged Java runtime dependencies.

## Run one complete family

The [reproducible checks](#repeat-the-checks) generate a small example under `check/models/default`. Replace that directory with your own prepared files for analysis.

```sh
java -jar omicsmatic.jar ldsc-tools h2-cts --scores check/models/default/scores.tsv --counts check/models/default/counts.tsv --tests check/models/default/tests.tsv --trait Trait --family Panel --blocks 20 --out panel
java -jar omicsmatic.jar ldsc-tools annotations --input panel/annotations.tsv --test coefficient --correction bonferroni --out adjusted
```

Supply one UTF-8 tab-separated file per option. Gzip files can use the suffix `.gz`. Keep names unique and case-sensitive. These excerpts show the layout for two targets.

**`--counts` supplies reference annotation counts.** Set M from the same reference and counting rule for every column. For example, sum matching chromosome `.l2.M_5_50` entries per annotation when using the common-variant definition. The number of rows in your GWAS cannot establish M.

```text
annotation	M	role
Base	950000	baseline
Liver	18000	target
Kidney	21000	target
AllGenes	320000	control
```

**`--scores` supplies ordered data.** The first four columns are fixed. Follow them with every annotation in counts-file order. Supply each SNP once, in genome order. The order determines contiguous delete blocks. Complete all rows even if they may fail the outlier filter.

```text
SNP	Z	N	weight_ld_score	Base	Liver	Kidney	AllGenes
rs1	1.5	74000	8.1	8.3	0.5	0.3	3.1
rs2	-0.9	73600	3.8	4.0	-0.02	0.1	1.8
```

**`--tests` specifies each conditional model.** List each target once. Name the joint control columns in order, separated by commas without padding. Use `-` only when the design deliberately has no additional controls. Every model includes all baseline columns. All declared controls must be used somewhere.

```text
name	target	controls
Liver_test	Liver	AllGenes
Kidney_test	Kidney	AllGenes
```

By default the intercept is estimated. Set `--intercept 1` to fix it at one. Blocks default to 200, capped at the input SNP count **before filtering**. Retain rows with Z² strictly below `max(80, 0.001 × max(N))`, or set `--chisq-max` to a positive bound. The target enters first, followed by its controls and the shared baseline. The [partitioned Java fit](../../src/main/java/org/jlinalg/xwas/StratifiedLdsc.java) uses fixed initial weights and consecutive delete blocks. The statistic is coefficient divided by its jackknife standard error. The upper normal tail tests for positive association. See the [LDSC cell-type procedure](https://github.com/bulik/ldsc/wiki/Cell-type-specific-analyses) and [original implementation](https://github.com/bulik/ldsc/blob/2fdeeb3b44379408794154993dbd6101b8946b7e/ldscore/sumstats.py#L233-L285).

## Read the output

Require exit 0 and check `analysis-status.json`, `manifest.yaml` and `WARNINGS.md`. The manifest includes input and output checksums.

| File | Use |
|---|---|
| `cell_type_results.txt` | Read target coefficients, standard errors and unadjusted one-sided P values in ascending P order. |
| `diagnostics.tsv` | Review model membership, SNP counts, threshold, blocks, intercept, initial and bounded weighting estimates, z and natural log P. Use log P for numerical underflow. |
| `deletes.tsv` | Inspect target coefficients with one contiguous block removed. Blocks start at 1. Intervals in the retained rows are zero-based and end-exclusive. |
| `annotations.tsv` | Pass the full panel to [annotation testing](ldsc-annotations.md) for Bonferroni or BH adjustment. The test name becomes the annotation label. |

**SKIP3** means an input is unavailable. Restore the named permitted file and retry in a new directory. **FAIL2** means no result is admitted. Check the complete design, score order, positive counts, finite values, block sizes, collinearity and target standard error. A later failed fit withholds all earlier model outputs. Correct the cause before rerunning.

**Capacity matters for genome-wide work.** The reader allows up to 2 million SNPs and 32 million panel score values. Each model permits up to 256 annotations and 8 million score values before filtering. With retained count n, block count b and p fitted parameters including a free intercept, require n × p² + b × p³ ≤ 500 million and b × (p × (p+1)/2 + p) ≤ 8 million. These limits can exclude full genome-wide panels. Use the upstream workflow with the complete population where necessary. Never trim SNPs, controls or failed blocks to fit these limits. Fewer than 200,000 input SNPs triggers a warning.

## Evidence and interpretation

The [comparison record](ldsc-seg/RESULTS.json) separates regression checks from checks on published summary tables.

* **Ten synthetic models** used 503 ordered SNPs across two chromosomes, with absent, shared, distinct and multiple controls. The free-intercept panel retained 501 SNPs and the fixed panel retained 498. The largest fit had 55 annotations. Across the original [Python 3 LDSC 2.0.1 CLI](https://pypi.org/project/ldsc/2.0.1/) and [CBIIT Hsq](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/regressions.py), maximum absolute differences were below 5 × 10⁻²¹ for coefficients and standard errors and 3 × 10⁻¹⁵ for P.
* **747 published coefficient tests** use the supplied coefficients and standard errors to check the positive-tail calculation and Bonferroni decisions at 0.05. All decisions agree with applying the exact family denominator to the published P values. The authors' SNP-level regression inputs and the exact historical 1.0.1 executions remain unverified.

| Article and source | Tests per family | Passing per family |
|---|---|---|
| [P150 metabolic syndrome](https://doi.org/10.1038/s41588-024-01933-1), [ST.22–24](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx) | 205, 489, 3 | 14, 25, 1 |
| [P162 Hashimoto’s thyroiditis](https://doi.org/10.1038/s41588-026-02704-w), [ST13 broad, ST13 immune, ST14 DICE](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447099.1/41588_2026_2704_MOESM4_ESM.xlsx), [Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13447099/#Tab2) | 8, 11, 15, 16 | 1, 2, 1, 1 |

P150 excluded the HLA region. Its ST.27 contains selected results and is excluded from the family checks. P162 used cell-type-specific expression with all-cell and baseline controls. Preserve the original annotation definitions when assembling the panel.

**Check P162 ST14 before interpretation.** Three DICE rows are bold. Only activated CD8+ T cells pass 0.05/15. The printed cutoff 0.0033 would exclude even that row. ST13 and Table 2 contain 35 rounded estimates. Recalculated P differs from the publication by up to 0.00515 there. Use reported P when assessing the paper.

### Additional catalog evidence for P244

[P244 GLEANR](https://doi.org/10.1016/j.ajhg.2025.07.003) also tested tissue-specific chromatin marks using stratified LD score regression. This is distinct from the cross-trait intercept calculation in the frozen catalog. The [released workflow](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/rules/tissue_enrichment.smk#L73-L78) requests 5,000 blocks. The [Table S5 workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.1/mmc2.xlsx) reports 110 tissue leads per factor for 58 factors. The verifier calls the packaged Java coefficient test directly on all 6,380 rows and compares raw P with the publication. **Do not recompute FDR on these selected leads.** The full analysis tested 489 markers per factor. Neither the original 5,000-block fits nor the FDR calculation is reproduced here.

## Repeat the checks

The [verifier](../../tools/literature/ldsc_seg/verify.py) needs Python 3.11, a JDK with source-file launch support (tested on JDK 21), the repository's pinned CBIIT archive and six public PMC files. Use a private environment. The comparison ran with NumPy 1.26.4, SciPy 1.11.4, pandas 1.5.3, bitarray 2.9.3 and openpyxl 3.1.5. Download the [2.0.1 wheel](https://pypi.org/project/ldsc/2.0.1/#files) and check SHA-256 `6780af857d866a7c3fc987aef346887a719ba8564cc33ec6e626ffc6940bac43`. Unpack it with the directory layout intact. Its command banner reports 2.0.0. Use the package hash for identification.

Save the linked workbooks as `P150.xlsx`, `P162.xlsx` and `P244.xlsx`, together with [P244.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.1/PMC12461026.1.xml), [P150.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC11549047.1/PMC11549047.1.xml) and [P162.xml](https://pmc-oa-opendata.s3.amazonaws.com/PMC13447099.1/PMC13447099.1.xml), in `inputs`. The verifier checks SHA-256 before reading them.

```sh
python -m zipfile -e ldsc-2.0.1-py3-none-any.whl oracle
python tools/literature/ldsc_seg/verify.py --jar omicsmatic.jar --ldsc oracle/ldsc-2.0.1.data/scripts/ldsc.py --inputs inputs --out check
```

Read `check/checked.json` only after success. Use `check/studies/audit.tsv` to inspect the exact source rows, reported values, Java calculations and original markings.
