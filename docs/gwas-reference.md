# Human GWAS reference panels and statistical methods

| Evidence | Tested operation | What to check before reuse |
|---|---|---|
| [R003, telomere length](https://pmc.ncbi.nlm.nih.gov/articles/PMC11387196/) | [BGENIX](bgenix.md) selects regional variants and [QCTOOL](qctool.md) selects the LD reference participants. | Prepare eligibility lists separately, including the female X-chromosome cohort. The random draw does not recreate the original participants. |
| [R010, metabolic traits](https://pmc.ncbi.nlm.nih.gov/articles/PMC12513840/) | The [released workflow](https://github.com/comp-med/ukb-mgwas/blob/9f1f1fb7c73433dfce264715d7bd7ff1657ddea6/03_finemapping/04_process_regions.smk#L118-L198) uses BGENIX, QCTOOL 2.0.7 and LDstore 2.0 before SuSiE. [Panel and LD guide](qctool.md) | The article calls the matrix program **LDscore 2.0**. That name is retained as a study-specific alias for the LDstore command identified in code. Do not use LD score regression for this step. Verify participants, alleles and matrix order. |
| R034, previous associations | [gwasrapidd lookup](gwasrapidd.md) retrieves and replays GWAS Catalog records for lead variants. | Record the API and capture date. Today's catalog can contain associations absent in March 2023. |
| R038, family-based heritability | [sparse-reml](sparse-reml.md) fits variance components to sparse relationship matrices. | The study used maximum likelihood. Check the genetic components, threshold and treatment of assortative mating before comparing estimates. |
| R043, RNF14 | [pics finemap](pics.md) uses lead P values and cohort-specific LD to assign single-signal probabilities. | Clump membership alone cannot determine these probabilities. Obtain the correct per-variant LD values. |

All five operations run in Java. The study methods set the scope. Comparisons use synthetic or public inputs and do not reanalyze the original individual-level cohorts. See the [line-level evidence](literature/gwas-reference/R010.json) and [panel comparison](literature/gwas-reference/comparison.json).

**SKIP3** means restore the requested input or dependency where permitted. Otherwise keep the run skipped. **FAIL2** means resolve the diagnostic before rerunning into a fresh output directory. Inspect warnings on successful runs, particularly sample coverage, missing dosages and allele direction. Restrict output access when identifiers are present.
