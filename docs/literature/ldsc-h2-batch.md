# Estimate SNP heritability for a set of GWAS

For joint baseline and target LD scores, use [stratified LD score regression](ldsc-stratified-panels.md). The partitioned model uses its own weights, filtering and annotation counts.

Use `ldsc-tools h2-batch` for an unpartitioned, single-trait LDSC analysis of one or more munged summary files. The Java command reads a shared LD reference once and fits each trait separately. A marker absent from one GWAS can still contribute to another. Use [rg-batch](ldsc-batch.md) for correlations, where each pair needs the same SNPs and aligned alleles. Use [Genomic SEM](../GENOMICSEM_PREPARATION.md) for a joint sampling covariance matrix.

**Check `analysis-status.json`, `WARNINGS.md` and every row of `traits.tsv`.** A partial batch preserves successful fits. Report only traits with status `OK` after reviewing the reference, marker coverage and uncertainty.

| Status | Required action |
| --- | --- |
| SKIP3, exit 3 | Restore the named file or read permission. If access is unavailable, keep that analysis skipped. |
| FAIL2, exit 2 | Correct the input, prevalence, LD reference or model problem. Check the retained and first-stage counts before reducing the number of jackknife blocks. |
| Both problems | Exit 2 takes precedence. Address missing files as well as invalid inputs. Use a new output directory for each attempt. |

A failed shared reference, trait list or output write prevents publication of a batch. A malformed trait does not supply an estimate. An excluded SNP in `variants.tsv` is a filter decision, never evidence of association.

## Use existing data

Create a UTF-8 tab-separated trait list. Resolve relative paths from the list directory. Use unique trait IDs and unique files. The first two columns alone request observed-scale estimates for all traits.

```tsv
trait	file	sample_prevalence	population_prevalence
height	prepared/height/complete.sumstats.gz	NA	NA
condition	prepared/condition/complete.sumstats.gz	0.23	0.047
```

Supply both prevalence columns or omit both. For a binary trait enter the sample case fraction and the population prevalence in that order. Each must be strictly between zero and one. Use two `NA` values for an observed-scale trait. The example numbers are synthetic.

Each summary needs unique `SNP`, signed `Z` and positive per-SNP `N`. Use consistent whitespace or tabs and optionally gzip. Additional columns are ignored. A univariate model squares Z and does no allele matching. Validate build, strand, allele quality, ancestry and sample-size definitions upstream. For native [munging](ldsc-munge/README.md), use `complete.sumstats.gz` because the panel-preserving file can contain unmatched rows with empty values.

With a joined reference and a known M, run the following command. Replace the illustrative M with the count for the actual LD reference.

```sh
java -jar omicsmatic.jar ldsc-tools h2-batch --traits traits.tsv --reference scores.tsv.gz --m 220000 --n-blocks 200 --out fitted --audit-variants yes --no-config --no-log
```

| Reference layout | Input contract |
| --- | --- |
| Joined table | `--reference` plus `--m`. Tab-separated `CHR SNP BP L2 W_L2` in genomic order. Use one row per SNP. |
| Separate whole files | `--ref-ld ref --w-ld wt` reads `ref.l2.ldscore.gz` and `wt.l2.ldscore.gz`, with plain files supported. Supply CHR, SNP, BP and a single LD score column. |
| Separate chromosomes | `--ref-ld-chr ref.@ --w-ld-chr wt.` reads each prefix for autosomes 1 through 22. The chromosome replaces @, or is appended when @ is absent. |

Separate files are joined by ID and checked for coordinate agreement. Supply sorted, unique IDs at nondecreasing positions within each autosome. Both sides can independently use one file or 22 files. Gzip takes precedence over plain when both exist. Only unpartitioned inputs are supported. The reader rejects missing split chromosomes, duplicate IDs, invalid numbers and unsorted panels. The [original reader](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/parse.py) can sort rows and drop duplicates. Check these differences when migrating inputs.

M counts variants represented by the reference, before any intersections. Separate inputs default to the reference prefix's `.l2.M_5_50`. Use `--not-m-5-50 true` to select `.l2.M` or supply an explicit `--m`. Counts are summed across reference chromosomes. Verify the source panel and frequency range.

## Model and outputs

The default follows the [CBIIT LDSC 3.0.2 univariate driver](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/sumstats.py#L283-L340). It estimates a free intercept using χ² < 30 and returns the larger values to the slope fit. Set `--two-step X` for a different positive threshold. An explicit `--chisq-max X` removes χ² ≥ X from **both** stages. The requested block count is capped at the joined SNP count before that global filter. A model can fail when too few SNPs remain.

Use `--intercept-h2 NUMBER` to fix the intercept and disable the second step. Justify this constraint from the study design. Use `--two-step off` for a single-step free fit through the [Hsq numerical core](https://github.com/CBIIT/ldsc/blob/6c673952cee74bd5c57aef1555a03b1c015399a0/ldscore/regressions.py). The full Python driver automatically selects 30 for an unconstrained univariate fit.

- `traits.tsv` gives the retained count, trait-only IDs outside the joint panel, missing trait rows, global exclusions, first-stage size, blocks and status. The manifest separately records reference-only and weight-only counts and input hashes.
- `estimates.tsv` includes observed h² and its SE, intercept and SE, mean χ², genomic inflation, attenuation ratio and SE, transformed h² and SE, scale, multiplier, mean N, M and per-variant coefficient. Ratios are unavailable for a fixed intercept or mean χ² ≤ 1. The [liability multiplier](ldscliability/README.md) treats both prevalence values as fixed.
- `deletes.tsv` gives the **observed-scale** delete-block h² and intercept. Each block number starts at one. Start and end are zero-based, half-open offsets in that trait's ordered retained rows. Different traits can have different boundaries.
- `--audit-variants yes` adds `variants.tsv` with joint panel IDs, χ², status (`RETAINED`, `ABSENT`, `CHISQ_MAX`) and first-stage membership. Each trait that passes file parsing and the Z-squared range check has one row per panel SNP. Missing or unreadable files and traits rejected during those checks have no rows. A subsequent model or prevalence error can leave audit rows without an estimate. Check the trait status before using them. Off-panel IDs contribute only to the outside count.

The existing [Java Hsq estimator](../vignettes/ldsc-heritability.md) limits a panel to two million rows and supports 2–10,000 blocks. Report unconstrained estimates honestly. Review extreme estimates, low SNP coverage and zero standard errors before interpretation. A negative attenuation ratio can arise with an intercept below one. Select [study-specific inference](ldsc-inference.md) and [inflation corrections](ldsc-calibration.md) separately.

## Adjust sample sizes

**Start with a baseline fit.** Use `--n-factors` only if the input N still
needs adjustment. A second adjustment can bias the estimates. Retain the
source and rationale for each multiplier. If those are unavailable, skip
the adjusted fit. The command cannot identify an earlier adjustment.

For a sensitivity run, append `--n-factors factors.tsv` and use a fresh
output directory. The example factors are synthetic.

```tsv
trait	n_factor
condition	1
height	1.2
```

The two columns must be tab-separated. Supply one finite positive decimal
per trait. Use 1 explicitly to leave N unchanged. Rows match the trait
list by ID. Reordering the rows has no effect.

* **SKIP3** means restore the factor file and read permissions. **FAIL2**
  on the shared file means check the header, repeated IDs, missing or extra
  traits, and factor values. Neither case admits any estimates.
* For each retained SNP, the fit uses `effective N = input N × n_factor`
  without rounding. This happens before estimation, including regression
  weights, both fitting stages and the block jackknife. SNP membership,
  Z and chi-square filters stay unchanged. If a product overflows or rounds
  to zero, the affected trait fails. Check `traits.tsv` for other fits.
* In an adjusted run, `sample-sizes.tsv` reports the retained count,
  multiplier, and both mean sample sizes for each successful trait.
  `estimates.tsv` uses effective N in `mean_n`. Its `factor` column still
  describes the liability transformation. The reported uncertainty treats
  the multiplier as fixed. The input manifest includes the factor file hash.
* Without `--n-factors`, the fit uses the original N and omits the extra
  table. The option applies only to `h2-batch`.

### Scope of the R038 check

[Supplementary Figure 10, PDF page 12](https://pmc-oa-opendata.s3.amazonaws.com/PMC12851931.1/41586_2025_9720_MOESM1_ESM.pdf#page=12)
compared univariate estimates across allele-frequency ranges. The authors
adjusted N using a ratio based on significant associations and the expected
test statistic under linear regression. The expectation used a variance
estimate corrected for winner's curse. The [author correction](https://doi.org/10.1038/s41586-026-11508-1)
concerns Extended Data Figure 2b.

**Do not substitute genomic inflation (`lambda_gc`) or the LDSC intercept.**
The authors' multipliers remain unverified. The command takes them as
inputs. Applying a single multiplier to variable per-SNP N extends the
scalar procedure described in the caption. Check whether the same factor
is appropriate for all retained SNPs and run different frequency panels
separately. This workflow neither reweights by mapping probability nor
changes GWAS standard errors, and it does not reproduce the study cohort.

### Verify the adjustment offline

From the repository root, run the [comparison](../../tools/literature/ldsc_h2_batch/verify_n_factors.py)
with Python 3.10 or later, Java 17 or later, a packaged JAR and a new directory.

```sh
python -B tools/literature/ldsc_h2_batch/verify_n_factors.py --java java --jar omicsmatic.jar --out new-check
```

The [72 synthetic models](../../src/test/resources/org/jlinalg/xwas/ldsc-hsq/PROVENANCE.json)
use frozen results from [CBIIT LDSC](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0).
Each adjusted fit has a paired fit with manually rescaled inputs.
The [comparison record](ldsc-h2-batch/N-FACTORS.json) covers 144 fits,
16,776 ordered SNP rows and 1,254 block deletions. The paired estimates,
variant audits and deletion tables agreed exactly apart from trait labels.
Against the frozen reference, the largest absolute difference in h² was
below 1.34 × 10⁻¹⁵. Mean sample sizes agreed within 1.46 × 10⁻¹¹.

## Run a synthetic example offline

In a fresh directory, save this as `example.py`. Python only generates the input files. Substitute the current executable JAR path for `omicsmatic.jar`.

```python
from pathlib import Path
import math
import random

rng = random.Random(1729)
with Path("scores.tsv").open("x") as scores, Path("study.tsv").open("x") as study:
    print("CHR", "SNP", "BP", "L2", "W_L2", sep="\t", file=scores)
    print("SNP A1 A2 P BETA N", file=study)
    for i in range(2200):
        ld = rng.uniform(2, 35)
        snp = "rs" + str(i + 1)
        print(1 + i // 100, snp, 100 + i, ld, ld, sep="\t", file=scores)
        z = rng.gauss(0, math.sqrt(1 + 0.04 * ld))
        print(snp, "A", "G", math.erfc(abs(z) / math.sqrt(2)), z / 100, 50000, file=study)
Path("traits.tsv").write_text("trait\tfile\nexample\tprepared/complete.sumstats.gz\n")
```

```sh
python example.py
java -jar omicsmatic.jar ldsc-tools munge --sumstats study.tsv --out prepared
java -jar omicsmatic.jar ldsc-tools h2-batch --traits traits.tsv --reference scores.tsv --m 220000 --n-blocks 10 --out fitted --no-config --no-log
```

All 2,200 synthetic markers were retained. The example produced observed h² of 0.196494, SE 0.027517 and intercept 0.958319. A small illustrative panel is insufficient for scientific inference.

## Paper context and validation

The [catalog](catalog-20261225-r16/tool-uses.tsv) records 56 LDSC uses in 47 papers. The [comparison record](ldsc-h2-batch/RESULTS.json) links 22 study records reviewed for this workflow. It separates XML mention locations from supplementary evidence. Examples include [P072](https://pmc.ncbi.nlm.nih.gov/articles/PMC10786718/) for ancestry-specific heritability, [P136](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525193/) for intercept and ratio diagnostics, [R022](https://pmc.ncbi.nlm.nih.gov/articles/PMC11634775/) for liability conversion and [R042](https://pmc.ncbi.nlm.nih.gov/articles/PMC13391353/) for metabolic-trait heritability. R042 Supplementary Figure 1 is on PDF page 7. R038 Supplementary Information pages 12 and 25–26 discuss comparisons and weighting. R040 pages 38–39 distinguish estimation from significance testing.

These checks use simulated data. The command leaves custom study weights, estimation of N multipliers, multi-annotation models, genetic correlations, original participant analyses and historical release equivalence outside its scope.

Run the [verifier](../../tools/literature/ldsc_h2_batch/verify.py) with the unmodified [source revision](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0) and LF source files. The tested environment used Python 3.13.13, NumPy 2.4.4, pandas 2.3.3, SciPy 1.17.1 and bitarray 3.8.0. The Python reader emits invalid escape and compression warnings on this environment. The independent comparison verifies the retained IDs and order for each fit.

```sh
python -B tools/literature/ldsc_h2_batch/verify.py --ldsc /path/to/ldsc --java java --jar omicsmatic.jar --report new-report.json
```

Three traits with different missing markers and sample sizes were fit under eight profiles. The comparison checked 49,762 ordered SNP rows, 24 fits, 240 block deletions, 702 numerical fields and 18 unavailable values. The largest absolute numerical difference was 2.67 × 10⁻¹⁵ or less. The declared absolute and relative tolerances are 10⁻⁹ and 10⁻⁸.
