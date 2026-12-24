# Fit stratified LD score regression from baseline and target panels

For [standardized conditional coefficients](ldsc-taustar.md), see each trait’s tau-star.tsv with overlap enabled. Check both SE definitions. The P092 script comparison requires 200 block deletes, all 22 chromosomes and a separate target-first model for each annotation.

Use `ldsc-tools partitioned` to estimate SNP heritability and conditional annotation coefficients for one or more munged GWAS. The Java command reads original LDSC score prefixes. Each fit uses all supplied LD columns together and its own SNP intersection. Use [h2-batch](ldsc-h2-batch.md) for one unpartitioned score.

**Check the reference and the result status before interpretation.** Choose matching ancestry, genome build, variant QC, LD-score version, frequency mask, annotations and weights. Supply already computed scores and already harmonized summary statistics. This command does no genotype processing, LD computation, ancestry matching, allele checking or automatic regional exclusions.

## Example

Use a tab-separated `traits.tsv`. Relative file paths are resolved beside this list. Each GWAS must supply `SNP`, `Z` and `N`. The list may also contain both `sample_prevalence` and `population_prevalence`. Supply two fractions strictly between zero and one for a binary trait, or `NA` in both columns for an observed-scale trait.

```text
trait	file
height	height.tsv
waist	waist.sumstats.gz
```

With the packaged JAR named `omicsmatic.jar` and the example files in the current directory, run

```sh
java -jar omicsmatic.jar ldsc-tools partitioned --traits traits.tsv --ref-ld base,target --w-ld wt --overlap-annot true --frqfile freq --n-blocks 10 --audit-variants yes --out fitted --no-config --no-log
```

To generate these synthetic inputs in an empty directory, run the following from the repository root, then use the example command from inside `panel-example` with the absolute path to your JAR.

```python
from pathlib import Path
from tools.literature.ldsc_stratified.panels import generate

folder = Path("panel-example")
folder.mkdir()
generate(folder)
```

The height example retains 2,143 of 2,146 joined SNPs. Its reference overlap uses 1,760 eligible annotation rows out of 2,640. GWAS coverage does not change that denominator. The 10 blocks are for this small test. The default is 200.

For autosomes 1 through 22 use the corresponding chromosome prefixes. The reader substitutes the chromosome number for `@`, or appends it if absent.

```sh
java -jar omicsmatic.jar ldsc-tools partitioned --traits traits.tsv --ref-ld-chr base.@,target.@ --w-ld-chr wt.@ --overlap-annot true --frqfile-chr freq.@ --n-blocks 10 --out split
```

## Required files and settings

| Input | Meaning |
| --- | --- |
| `--ref-ld base,target` | Ordered, distinct prefixes. Each `.l2.ldscore` table needs CHR, SNP, BP and one or more scores. Use identical sorted SNPs and coordinates across panels. Column names have a zero-based panel suffix, for example `tissueL2_1`. |
| `--w-ld wt` | A separate `.l2.ldscore` table with one weight score. Only shared markers enter a fit. Confirm positions agree wherever IDs match. |
| Default counts | Each prefix needs a plain `.l2.M_5_50` row in score order. In split mode these are chromosome contributions. For all variants use `--not-m-5-50 true` and `.l2.M`. A comma-separated `--m` overrides the files with one total per original column. |
| `--overlap-annot true` | Supply each reference prefix's `.annot` table with CHR, SNP, BP, optional CM and corresponding annotations in score order. Keep the same annotation names across chromosomes. Include every LD marker and the remaining reference variants. |
| `--frqfile freq` | Common-variant overlap requires a matching `.frq` with SNP and either MAF or FRQ in annotation order. The frequency must be strictly above 0.05 and below 0.95 to contribute. Omit frequency files for all variants or when overlap is off. |

Scores, annotations and frequency tables accept whitespace-delimited plain text or the same filename with `.gz`, which takes precedence. Sort by chromosome and position. Use distinct SNP identifiers. Keep frequency files in the same whole or split layout as annotations. Counts must equal the eligible sums exactly for binary annotations. For quantitative columns the allowed difference is 10⁻⁷ times the larger of one and the sum of absolute values.

The fit removes constant score columns before SNP joins and needs at least two varying scores. It uses the partitioned Hsq fixed initial weights, with the intercept estimated by default or fixed by `--intercept-h2 1` or another finite value. It retains Z² strictly below the larger of 80 and 0.001 times the largest **joined** N, unless you supply `--chisq-max`. The requested block count is capped at the joined count before filtering. Too few remaining rows or a singular model can prevent a fit. Check all block deletions.

The current limits include 256 scores, two million LD rows, 256 million design cells and separate limits on block storage and computation. Allow enough Java heap for the SNP indices, any full annotation universe, scores and regression work arrays. The larger comparison used 220,000 rows and 59 scores without overlap at `-Xmx1800m`. Larger panels can need considerably more memory.

## What to use

1. Read `analysis-status.json`, `WARNINGS.md` and `traits.tsv`. Only **OK** traits enter `estimates.tsv`. The `directory` field gives the original list ordinal. A partial batch preserves successful fits.
2. Check `retained`, `joined`, `outside_panel`, `chisq_max`, `blocks` and `scale`. Use `--audit-variants yes` to retain ordered `snps.tsv`. Only the total `h2` and `se` are converted to liability scale. Observed totals remain available. Coefficients, covariance and delete estimates stay on the observed scale.
3. Read `columns.tsv` for the retained annotation sums. Within each trait, `coefficients.tsv` gives conditional estimates and the allocation Mⱼ × coefficientⱼ. For overlapping categories use `overlap.tsv` for category proportions, enrichment and associated tests. The shared `products.tsv` gives the annotation cross-products in that calculation. Quantitative annotations give weighted sums. A negative sum can produce a signed `enrichment_se` in the upstream formula. **Do not interpret a negative value as a standard error.** Check the units and conditional coefficient uncertainty.
4. Use `covariance.tsv` and `deletes.tsv` for further checks. Block numbers start at one. Row intervals start at zero and exclude the end. Missing or undefined entries remain `NA`.

**SKIP3** means required files are missing or unreadable. Restore them with appropriate access. **FAIL2** means an input, model or invocation failed. Read the named error, check panel order, counts, filters and rank, then retry in a new directory. A shared reference failure admits no estimates. Failures take precedence over skips in the process exit code. Existing output directories are protected.

## Test a planned family of annotations

To test two positive conditional coefficients for height, save this tab-separated list as `models.tsv`. Keep the nuisance baseline columns in the fitted model. Include every planned hypothesis in the family.

```text
family	family_size	trait	annotation	format	path
targets	2	height	tissueL2_1	native	fitted/trait-1/overlap.tsv
targets	2	height	enhancerL2_1	native	fitted/trait-1/overlap.tsv
```

```sh
java -jar omicsmatic.jar ldsc-tools annotations --models models.tsv --test coefficient --correction bh --out tested
```

This applies Benjamini–Hochberg adjustment to the two one-sided normal tests. Enrichment uses a different null hypothesis. See [annotation testing](ldsc-annotations.md) for other test definitions and corrections.

## Evidence and limitations

Fourteen [catalog studies and their methods checks](ldsc-stratified-panels/RESULTS.json) informed the scope. [P182](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639091/) motivated the 53 plus six column example, [P104](https://pmc.ncbi.nlm.nih.gov/articles/PMC13649572/) used continuous annotations, and [P187](https://pmc.ncbi.nlm.nih.gov/articles/PMC12805840/) used one-sided testing and multiple-testing adjustment. These examples do not establish the authors' exact command lines, annotation files, software revisions or results. The tests below use synthetic data.

For independent comparison, use [CBIIT LDSC 3.0.2](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0) at the linked revision with LF line endings. The verifiers check the source hashes. The recorded run used Python 3.13.13, NumPy 2.4.4, SciPy 1.17.1, pandas 2.3.3 and bitarray 3.8.0. Python is only required for comparison. From the repository root, supply paths to your LDSC checkout and packaged JAR and choose new report paths.

```sh
python tools/literature/ldsc_stratified/panels.py --ldsc /path/to/ldsc --jar /path/to/omicsmatic.jar --report panels.json
python tools/literature/ldsc_stratified/wide.py --ldsc /path/to/ldsc --jar /path/to/omicsmatic.jar --report wide.json
```

The small comparison checks 12 fits, 120 deletions, 25,794 ordered SNP rows, 1,124 numbers and 28 unavailable values. The [upstream split annotation reader](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/parse.py#L212-L258) references an unassigned file handle on this Python runtime. For split cases the verifier reads split scores, weights and counts through LDSC and supplies the identical annotation and frequency rows concatenated in chromosome order to the upstream overlap calculation. Java reads the split files directly. The wide comparison checks another 3,122 numbers including all 50 delete estimates for each coefficient and the intercept.

Checks allow 10⁻⁹ absolute or 10⁻⁸ relative error. For two analytically zero standard errors of the all-SNP baseline, both estimates must be between zero and 10⁻⁷ because roundoff precedes a square root. The largest small-model difference was 5.27 × 10⁻⁹ and the largest wide-model difference was below 1.02 × 10⁻¹⁴.
