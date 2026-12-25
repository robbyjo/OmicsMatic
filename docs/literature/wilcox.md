# Check gene burden results across studies

**Check the source before interpreting an overlap.** In [Wilcox et al., AJHG, 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/) the seven GWAS Catalog deposits and the first seven supplementary sheets disagree on eight study–gene selections at *p* < 0.001. The melanoma file gives DCX a Z score of −72,971,065.6316161 and *p* = 0. Preserve this row for reconciliation. Review its numerical reliability before drawing conclusions or taking logs.

The authors list HGNChelper, gtools, tibble and dbplyr for data manipulation and analysis. Their statement gives no function calls, database or exact map. The operations below are independent checks of the deposited summaries. They cannot establish the original code or reproduce the participant-level analysis.

## Run the Java audit

Use a new output directory for every command. Supply a plain UTF-8 TSV with exactly these four columns, no quoting or padding, one row per study and original gene key and at least two studies. Give a finite Z score and a probability from 0 through 1. The map is a separate, ordered, two-column TSV with headers `Symbol` and `Approved.Symbol`. Keep duplicate mappings. Use the R export below to obtain the historical map, or provide a map with a documented date.

```text
STUDY	Gene	Z_score	pval
A	ATM	4.1	0.00004
B	ATM	3.6	0.00032
B	BRCA2	2.0	0.0455
```

```sh
java -jar omicsmatic.jar burden-table audit --input burden.tsv --map hgnc.tsv --out native --no-config --no-log
```

* `symbols.tsv` reports exact approval and a suggestion for each distinct label using the default human rules in [HGNChelper 0.8.9](https://github.com/waldronlab/HGNChelper/blob/7f76944919a56e3059f25814299ceb4689ecf041/R/checkGeneSymbols.R). Review the map date, case changes, ambiguous targets separated by ` /// ` and unmapped suggestions marked `NA`. The literal input alias `NA` is a valid key in the historical map. Chromosome-specific and mouse rules are outside this command.
* `pairs.tsv` enumerates unordered pairs in first-seen study order, equivalent to [gtools](https://cran.r-project.org/package=gtools) `combinations(n, 2)` on integer indices. Only exact gene keys tested in both studies enter `SHARED`. `HIT1` and `HIT2` count strict *p* < `--threshold` (default 0.001) within that intersection. `BOTH` counts shared hits and `CONCORDANT` counts shared hits with the same nonzero Z sign. Pairs with no common genes get zeros. Suggestions never merge or rename keys.
* With `--rscript` the [R adapter](../../src/main/resources/org/jlinalg/cli/burden-table.R) constructs a typed tibble with unique names, translates the join and grouped counts through dbplyr, collects them from in-memory SQLite, orders them using gtools and checks every field against Java. Review `audit.sql`, `audit-versions.txt` and `audit-counts.tsv`. Study indices are one-based in encounter order.

## Recheck the public data for R052

Use Python 3 with openpyxl. The optional [downloader](../../tools/literature/wilcox/fetch.py) checks the sizes and SHA-256 hashes of 18 public files. For offline use, put the same four [article and supplement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/#associated-data) files and the seven pairs of [GWAS Catalog](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90503001-GCST90504000/) TSV and YAML files in `refs` with the names in [study.py](../../tools/literature/wilcox/study.py). Accessions run from GCST90503274 through GCST90503280. Never replace a failed checksum with a new one without checking the source revision.

For the precise comparison use R 4.3.3 with [HGNChelper 0.8.9](https://github.com/waldronlab/HGNChelper/tree/7f76944919a56e3059f25814299ceb4689ecf041), gtools 3.9.5, tibble 3.2.1, dbplyr 2.5.0, dplyr 1.1.4, DBI 1.2.3 and RSQLite 2.3.9. The reported dplyr 1.0.9 is below the [dbplyr 2.5.0 minimum](https://raw.githubusercontent.com/cran/dbplyr/2.5.0/DESCRIPTION). SQLite and the compatible dplyr version are validation choices. The package's human map is dated 4 April 2022. Use the full Rscript executable path in place of `/path/to/Rscript`.

```sh
python -B tools/literature/wilcox/fetch.py --out refs
python -B tools/literature/wilcox/study.py --refs refs --out study
Rscript --vanilla tools/literature/wilcox/oracle.R hgnc.tsv
java -jar omicsmatic.jar burden-table audit --input study/burden.tsv --map hgnc.tsv --out checked --threshold 0.001 --rscript /path/to/Rscript --no-config --no-log
Rscript --vanilla tools/literature/wilcox/oracle.R rechecked-map.tsv checked/symbols.tsv
python -B tools/literature/wilcox/compare.py --input study/burden.tsv --audit checked --threshold 0.001 --require-r
```

The [symbol check](../../tools/literature/wilcox/oracle.R) calls the original package. The [decimal comparison](../../tools/literature/wilcox/compare.py) checks raw keys and pair counts independently. For another threshold, change both threshold arguments and use new output names. The Java command works without R when a map is available. Omit `--rscript` and `--require-r` for that route.

**If dependencies are missing**, restore the file or install compatible packages in the R library visible to `Rscript --vanilla`. When installation is unavailable, skip the dependent check. A requested but unavailable runtime returns `SKIP3`. Invalid values, duplicate keys and disagreements return `FAIL2`. Read stderr, `analysis-status.json` and `WARNINGS.md` before using results. Correct the cause and retry with a new output directory.

## Validation findings

All 107,275 rows cover 15,351 distinct gene labels, all approved in the historical map. Each of the 21 study pairs was checked at all three Table 2 cutoffs. All 21 single-study counts also match Table 2.

| Strict cutoff | Study pairs | Joint hits summed over pairs | Concordant |
| --- | ---: | ---: | ---: |
| 0.001 | 21 | 16 | 16 |
| 0.0001 | 21 | 3 | 3 |
| 0.0000025 | 21 | 0 | 0 |

A gene can contribute to multiple pairs. Inspect `study/published.tsv` and `study/study.json`. The supplementary sheets contain 614 entries, the Catalog selects 618 and 612 occur in both selections. Only 326 workbook rows agree exactly with the deposited Z and *p* values after numeric parsing. PHF8, REPS2, SLC9A7, M1AP, GPSM3 and DCX pass only in the Catalog selection. ZNF442 and CHEK2 occur in the workbook but lie above the Catalog cutoff.

The article gives GSCST90503278 for kidney. The [kidney metadata](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90503001-GCST90504000/GCST90503278/GCST90503278.tsv-meta.yaml) specifies GCST90503278. The kidney table prints EX0C7 with a zero and the Catalog uses EXOC7. The ST 6 sheet and opening caption specify bladder while a repeated caption mentions kidney. Keep these differences visible when reconciling the sources.

## Fit carrier likelihoods

**Use all eligible genes to estimate the prior.** The published hit lists are selected. With only a selected panel, score it using independently estimated `--alpha` and `--eta`. Do not interpret the panel total as a genome-wide estimate. Use one row per gene, trait and sex. The command uses aggregate carrier counts. A Z score or a list of significant genes cannot reconstruct these strata.

The model follows [Wilcox et al., Tables 1, 3 and 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC12081281/) and the [supplementary methods, pages 3–10](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081281.1/mmc1.pdf). The Java implementation runs without R. For fitted models, `--rscript` requests an additional check with base R `integrate` and `optim(method="L-BFGS-B")`. Give the path to the Rscript executable. The article reports R 4.3.3. We tested R 4.6.1. The study gives no separate optimizer version. Its original starting points and exact rate bounds were unavailable.

### Prepare a tab-separated file

Use the exact header shown here in a plain or gzip-compressed UTF-8 file. These two illustrative rows have no family history information.

```tsv
trait	gene	stratum	n0	n1	n2	n3	c0	c1	c2	c3
A	G1	F	1000	0	100	0	12	0	4	0
A	G2	F	1000	0	100	0	15	0	1	0
```

Each `n` is the number of people, **including carriers**. Each `c` is the number of carriers in that cell. For a source that reports noncarriers separately, add carriers to noncarriers for the denominator. The four indices are controls without family history, controls with history, cases without history and cases with history. Without family history, use only slots 0 and 2. Every count must be an integer from zero through 2,147,483,647 and each carrier count must fit its denominator.

Use F, M or both for each trait, with the same strata for all genes within a trait. Each supplied stratum must include cases and controls. Designs with a family-history-only stratum lacking cases are outside this implementation. Use consistent definitions across genes and verify callability upstream. For joint fits, supply exactly two traits with identical gene keys. The first trait encountered is trait 1. The second trait is reordered to the first gene list. Investigate sample overlap and dependence before using the product likelihood.

```sh
java -jar omicsmatic.jar burden-table likelihood --input panel.tsv --alpha 0.037 --eta 2.4 --out scored
java -jar omicsmatic.jar burden-table likelihood --input all.tsv.gz --out individual
java -jar omicsmatic.jar burden-table likelihood --input pair.tsv --mode full --out joint
java -jar omicsmatic.jar burden-table likelihood --input pair.tsv --mode marginal --rscript /usr/bin/Rscript --timeout 1800 --out checked
```

Use the path to the installed JAR and a new directory for every run. Choose the mode according to the question.

| Mode | Estimated quantities |
| --- | --- |
| `single` (default) | Fit the risk fraction α and exponential rate η separately for each trait. Supply both to score with a fixed prior. |
| `full` (method 1) | Refit both rates and the four joint probabilities subject to a unit sum. |
| `marginal` (method 2) | Retain both single-trait fractions. Refit the rates and probability of joint association. |
| `fixed` (sensitivity analysis) | Retain both single-trait fractions and rates. Fit only the overlap probability. |

### Read the model output

- `single.tsv` gives α, η and the log likelihood relative to all genes having zero effect. The prior is a point mass at zero plus an exponential distribution for positive log effects. Rates range from 0.05 to 50 in this implementation. At α = 0 the rate is unidentified. Ignore its placeholder value and conditional effects.
- `genes.tsv` gives log Bayes factors, posterior probabilities, the conditional means of β and exp(β), and the posterior-weighted familial relative risk (FRR) λ and its percentage. The two means condition on association. The model weights cells by 1 + k × (exp(β) − 1), where k is 0, 0.5, 1 or 1.5 respectively. The likelihood conditions on each stratum's total carriers.
- `summary.tsv` reports the median relative risk among associated genes, 1 plus the sum of the FRR increments and 100 × log₂ of that total. This last quantity assumes overall FRR of two. The female frequency formula on page 5 is used without a CNV correction. Male-only FRR and divergent moments appear as NA. The conditional mean of exp(β) diverges when η plus the combined carrier count in slot 0 is at most one.
- `joint.tsv` and `posteriors.tsv` use the order neither, first only, second only, both. The joint likelihood ratio compares the fitted model with independent single-trait fits. Treat the one-degree-of-freedom chi-square tail as nominal near a boundary. `association.tsv` contains the enrichment odds ratio and two conditional probabilities. Ratios with a zero denominator are NA.
- Java uses Gauss–Legendre integration with a separate analytic tail. It profiles mixture probabilities and searches the rates with Brent or BOBYQA optimization. Check boundary warnings and alternate fits. The optional R check starts at the Java estimates and requires convergence and an absolute log-likelihood difference at most 10⁻⁶ in `optim.tsv`. The independent simulation check below uses its own starting values.

**If a run stops**, read `WARNINGS.md` and `analysis-status.json`. Exit 3 means a prerequisite is missing. Restore the input or install R where permitted and supply the executable path. If installation is unavailable, skip the requested R check. Exit 2 indicates invalid inputs, a failed optimization or a failed comparison. Inspect the diagnostic, counts, gene keys and bounds. Retry in a new directory. Failed or skipped analyses publish no model tables.

### Check the published estimates

The [workbook](https://pmc-oa-opendata.s3.amazonaws.com/PMC12081281.1/mmc2.xlsx) supplies 115 selected ovarian genes and 80 selected endometrial genes in Tables S3 and S2. We scored them with the rounded Table 3 parameters. Matching exact names gave 61 ovarian comparisons with S16 and one endometrial comparison with S15. S16 supplies the label REXO5. The article's Table 3 spells this REX05. We retained the workbook key.

**The available inputs do not reproduce the study estimates.** Above 0.9 both sources identify BRCA1 and BRCA2 for ovarian cancer and MSH6 for endometrial cancer. At 0.5, CHEK2 crosses the ovarian threshold only in the calculation from S3 (0.5248 versus 0.3791 in S16). The largest ovarian probability difference is 0.2386 for USP20. Endometrial MSH6 has a conditional mean relative risk of 35.46 versus 19.01 in S15. The paper used CNV-adjusted frequencies for FRR. Obtain the full model counts, precise fitted parameters, exclusions and CNV adjustment before attributing the differences to a cause or reporting study replication.

[Validation record and individual differences](wilcox/likelihood.json) · [Independent R controls](../../tools/literature/wilcox/reference.R) · [Packaged comparison](../../tools/literature/wilcox/check_likelihood.py)

To repeat the controls, use Python 3, Java and R. The optional public comparison requires openpyxl, pypdf and original `mmc1.pdf` and `mmc2.xlsx` in the supplied directory. The script verifies both checksums. Omit `--refs` to run the synthetic controls alone.

```sh
python -B tools/literature/wilcox/check_likelihood.py --jar omicsmatic.jar --rscript /usr/bin/Rscript --out controls --refs supplements
```
