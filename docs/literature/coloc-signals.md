# Compare GWAS and QTL signals with coloc and SuSiE

[Calculate detection-weighted colocalization fractions](coloc-mspa.md) with `coloc-signals mspa`. For P097 check the peptide denominator in Tables 8 and 10 separately from the Tarkin and QMDiab replication calls in Table 2.

**Only PP3 and PP4 available?** [Review reported colocalization probabilities](coloc-reported.md) without filling in missing hypotheses. R035 uses separate decisions for plasma proteins and primary tissues. Check allele order before interpreting effect directions.

**Check the shared prior in P201.** [GWAS decision intervals](coloc-intervals.md) reproduced all 68 passing comparisons and 565 published ranges. Reweighting the released evidence to the prior stated in the paper left two passes. Read the warnings about unavailable and invalid grids.

**Review prior sensitivity before interpreting H4.** [Java coloc analysis](coloc-prior-diagnostics.md) matched all 4,506 P212 calls and sensitivity fractions. Inspect the 152 comparisons with invalid probabilities and the separate Table S9 discrepancies.

For P234 study summaries, [group credible sets in Java](colocgroups/README.md). The groups command takes deposited pairwise results, computes connected components and reports direct GWAS links separately. Check the Figure 2D discrepancy before interpreting single-type QTL groups.

Use `coloc-signals` to ask whether the same variant could explain two regional association signals. Supply a list of comparison regions and identify which ones belong to the same gene, protein or other reporting group. Choose the original R models (default) or Java for single-causal approximate Bayes factors (ABF) and [multi-signal SuSiE](coloc-susie.md). Both paths check posterior distributions, rank variants and report the highest H4 in each complete group. Each distinct trait entry is fitted once in SuSiE mode.

**Read `analysis-status.json`, `WARNINGS.md` and `comparisons.tsv` first.** Only comparisons marked `OK` yield reportable signal rows. A group can have a maximum even if no comparison passes the evidence threshold. Neither a maximum nor a threshold provides control of the false discovery rate.

## Run ABF batches with Java alone

Use Java 17 or later. Prepare the two manifests below and set every `ld` field to `NA`. For example, this command uses a strict H4 cutoff and a minimum H4/H3 ratio. Choose priors and thresholds for your study before running it.

```sh
java -jar omicsmatic.jar coloc-signals --engine native --method abf \
  --traits abf-traits.tsv --pairs pairs.tsv --out java-results \
  --p1 1e-5 --p2 1e-5 --p12 1e-6 --h4 0.8 --odds 5
```

The Java engine uses the [single-pair ABF implementation](../vignettes/coloc-abf-workflow.md) with uniform priors across variants. It accepts coefficients and variances, P values with minor allele frequencies, or a different format per trait. It computes evidence on the intersection of at least two exact SNP IDs. The prior check uses each full input before intersection. Reused trait snapshots are cached up to one million total variants. Larger batches may reread snapshots.

**Check model assumptions.** ABF allows at most one causal variant per trait in a region. For multiple signals use SuSiE with signed LD via either engine. Omit `--rscript` and `--timeout` in native mode. The default R engine never switches models automatically. Check `runtime.tsv` for the selected engine. When subtracting nearly equal evidence terms for H3, Java uses the [6.0.3 cancellation rule](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/claudia.R). An H3 of zero can leave a requested odds test unresolved. Older [5.2.3](https://github.com/cran/coloc/blob/5.2.3/R/claudia.R) can give an undefined result in this case. Inspect warnings before comparing versions.

## Install and check the R runtime

For the default `--engine r`, use Java 17 or later and R with **coloc 5.2.3 or 6.0.3 and susieR 0.14.2**. Both dependencies are required. The command uses the R library visible to `Rscript --vanilla`. Set `R_LIBS_USER` before starting Java if it is outside the usual library paths. In an environment where installation is permitted, use a dedicated library. For example, with [remotes](https://cran.r-project.org/package=remotes) installed, run in R:

```r
remotes::install_version("susieR", version="0.14.2", upgrade="never")
remotes::install_version("coloc", version="5.2.3", upgrade="never")
sapply(c("coloc","susieR"), function(p) as.character(packageVersion(p)))
```

Source packages can require a compiler. Use a matching binary where available. The other validated coloc version is [6.0.3 at this source revision](https://github.com/chr1swallace/coloc/tree/27776b1bb14e19d1542798ac7477fa378fc2fc0d). If the runtime is unavailable, **skip the affected comparisons**. The command reports `SKIP3` with restoration instructions. The separate [native ABF workflow](../vignettes/coloc-abf-workflow.md) can run a single comparison in Java.

## Prepare regional input

Supply two plain UTF-8 tab-separated manifests with the exact headers below. Replace the example data with your own. A trait ID identifies a particular trait **and region**. Reuse that ID when comparing the same regional data. Use different IDs for different windows. Paths are relative to the trait manifest. Statistics and LD files can be gzip compressed with the suffix `.gz`.

`traits.tsv`

```text
trait	type	n	sdY	s	stats	ld
rna1	quant	8000	1	NA	rna.tsv	rna.ld.tsv
protein1	quant	6400	1	NA	protein.tsv	protein.ld.tsv
disease1	cc	50000	NA	0.24	disease.tsv	disease.ld.tsv
```

`pairs.tsv`

```text
comparison	group	trait1	trait2
rna-protein	gene1	rna1	protein1
rna-disease	trait-gene1	rna1	disease1
protein-disease	trait-gene1	protein1	disease1
```

* Set `n` to the integer sample size (at least 3). For a quantitative phenotype supply its positive standard deviation `sdY`, using 1 only for a standardized phenotype. For a case-control phenotype supply `s`, the fraction of cases, strictly between zero and one. Write `NA` in unused fields.
* Use distinct trait and comparison IDs. Trait, comparison and group names start with an ASCII letter or digit and can include dots, underscores, colons and hyphens up to 128 characters total. A comparison requires two different traits and statistics paths. Within a group, duplicate and reversed pairs are rejected. Both manifests allow up to 100,000 records.
* Keep the ancestry, genome build, variant identifiers, strand and effect alleles consistent. Use **signed** LD correlations for the same effect coding as the regression coefficients. The files carry no allele columns. Java and R cannot infer mismatched effect coding from an ID. Resolve these issues before fitting. No variant selection, harmonization, clumping or regional window definition is performed here.

Each summary file needs the following columns in order. Use regression coefficient variances, meaning squared standard errors.

```text
SNP	beta	varbeta
rs1	0.10	0.0004
rs2	-0.02	0.0009
```

For SuSiE, give a square LD matrix per trait with the same ordered SNP IDs on both axes as in its own statistics. The two traits need at least two shared variants. The matrix must have a unit diagonal, entries in [−1,1] and symmetry within numerical tolerance. A Cholesky check uses a diagonal tolerance of 10⁻⁸. The model receives the supplied matrix unchanged. Memory grows quadratically with the number of SNPs in the region.

```text
SNP	rs1	rs2
rs1	1	-0.25
rs2	-0.25	1
```

For single-causal ABF comparisons, set every `ld` field to `NA`. Instead of beta and variance, either trait may supply `SNP`, `pvalues` and `MAF` in that order, with P in (0,1] and minor allele frequency in (0,0.5]. Use unique variant IDs containing ASCII letters, digits, dots, underscores, colons, plus signs or hyphens, starting with a letter or digit. The names `null` and `NA` are reserved.

## Run the models

```sh
java -jar omicsmatic.jar coloc-signals --method susie \
  --traits traits.tsv --pairs pairs.tsv --out results \
  --effects 5 --purity 0.5 --overlap 0.5 --coverage 0.95 --iterations 100
```

The [SuSiE model](https://chr1swallace.github.io/coloc/reference/coloc.susie.html) uses `runsusie` and `coloc.susie`. The command supplies signed Z from beta and variance, sample size and LD to the upstream model. The example shows the defaults. Choose the effect limit, credible-set coverage and minimum absolute within-set correlation before looking at the results. The adapter checks the complete set against the requested purity after fitting. Failure to converge by the iteration limit is an error. The [posterior overlap filter](https://chr1swallace.github.io/coloc/reference/coloc.bf_bf.html) can remove pairs before ranking. Only retained pairs compete for the maximum.

```sh
java -jar omicsmatic.jar coloc-signals --method abf \
  --traits abf-traits.tsv --pairs pairs.tsv --out abf-results \
  --p1 1e-4 --p2 1e-4 --p12 1e-6 --h4 0.8 --odds 5
```

The [single-causal model](https://chr1swallace.github.io/coloc/reference/coloc.abf.html) uses `coloc.abf`. The example sets the shared prior explicitly. In both models the two marginal priors default to 10⁻⁴. The shared prior defaults to 10⁻⁵ for ABF and 5 × 10⁻⁶ for SuSiE. Use defensible variant-level priors for the region. In default checked mode, the marginal prior for each trait times the number of variants must be below one. The same restriction applies to the shared prior and number of shared variants. For per-SNP exclusive priors see [P219 and the SuSiE prior options](coloc-susie.md#match-the-study-design). Use `--rscript` for a specific executable and `--timeout` to change the 3,600-second limit for the entire R run.

## Study-specific decisions

| Study | Operation and settings |
| --- | --- |
| [P157, blood eQTLs and pQTLs](https://pmc.ncbi.nlm.nih.gov/articles/PMC11525184/) | The benchmark compared single-causal statistics from P values with SuSiE comparisons across pure mRNA and protein credible sets. Group the latter by gene and use maximum H4. Specify the purity appropriate to your analysis. This does not implement the separate main CLPP analysis. |
| [P189, protein QTLs and PCOS](https://pmc.ncbi.nlm.nih.gov/articles/PMC11639085/) | Prepare each pQTL window of ±500 kb, group the separate comparisons by protein and use ABF with `--p12 1e-5 --h4 0.8`. Inspect the strongest H4 per protein. |
| [P201, splicing and blood traits](https://pmc.ncbi.nlm.nih.gov/articles/PMC11568790/) | The paper specified coloc 5.2.3. Use `--p12 1e-6 --h4 0.8 --odds 5` for its posterior criteria. Both inequalities are strict. |
| [P170, regulatory QTLs](https://pmc.ncbi.nlm.nih.gov/articles/PMC12597823/) | Use ABF with `--h4 0.5 --coverage 0.95`. Read the conditional SNP sets for comparisons passing the regional threshold. |

These mappings cover selected statistical steps. Prepare study-specific regions and filters separately. The paper comparisons do not establish a universal threshold.

## Interpret and troubleshoot

* **Exit 3, SKIP3.** Restore the named files or install the required runtime where permitted. If installation is unavailable, leave the affected work skipped. R and package errors can affect every comparison.
* **Exit 2, FAIL2.** Check the named inputs, LD ordering, signed allele coding, sample sizes, model convergence and probability diagnostics. Correct the cause and choose a fresh output directory. A failure takes precedence over a skip.
* **Exit 0.** Inspect each comparison. `NO_RESULT` means no credible set was available in at least one trait or the posterior overlap rule left no eligible pairs. Do not replace absent H4 values with zero.
* For any global failure, discard incomplete output. For a partial batch, use only `OK` comparisons. Check `WARNINGS.md` even on success. The R engine also writes `R.log` when it runs. Preserve these files privately if the paths or identifiers are sensitive.

| File | Contents |
| --- | --- |
| `comparisons.tsv` | Status and explanation for every planned comparison, when the plan and runtime were available. |
| `signals.tsv` | One row per eligible pair of signals, with SuSiE component numbers or 0,0 for the single-causal model. H0 means neither trait, H1 first only, H2 second only, H3 two distinct signals and H4 a shared signal. |
| `maxima.tsv` | Highest H4 for every group with all comparisons successful, preserving exact ties. Includes the decision. A maximum below the cutoff is still shown. |
| `snps.tsv` | Decreasing probability conditional on H4, ordinal rank, cumulative mass and `in_set`. Membership requires a passing regional decision. The set includes the first SNP reaching coverage and all exact ties at that boundary. This tie rule is an implementation choice. |
| `susie-sets.tsv` | Membership, achieved coverage and minimum absolute within-set correlation for each fitted SuSiE trait signal. These per-trait diagnostics can include traits without an eligible comparison. |
| `options.tsv`, `runtime.tsv`, `inputs.tsv`, `traits.tsv` | Settings, runtime versions and the mapping from trait IDs to input snapshots and SHA-256 checksums. Snapshot names identify the inputs and are temporary. Retain the original data and manifests to repeat the analysis. |

By default H4 must exceed `--h4` (default 0.8). Choose `--h4-rule ge` to include equality. A positive `--odds` also requires H4/H3 to exceed the chosen value. At zero H3 the ratio is undefined and may reflect numerical underflow. Requiring the ratio yields `UNRESOLVED` if H4 passed. H4/(H3+H4) is reported separately and is also undefined when both are zero. A regional or conditional probability outside [0,1], a nonfinite number or a sum differing from one by more than 10⁻⁸ prevents admission. The workflow does not renormalize invalid results.

## Reproduce the software checks

With Python 3, R and Java on the test machine, run from the repository root with the executable and JAR paths for your installation:

```sh
python docs/literature/coloc-signals/verify.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --out check.json
```

[The independent R script](coloc-signals/reference.R) generates three traits with 120 SNPs each and fits the original models directly. [The verifier](coloc-signals/verify.py) compares the JAR against these results by comparison, component IDs and SNP, including maxima, thresholds and credible-set membership. With susieR 0.14.2 we tested both [coloc 5.2.3](https://github.com/cran/coloc/tree/5.2.3) and [6.0.3](https://github.com/chr1swallace/coloc/tree/27776b1bb14e19d1542798ac7477fa378fc2fc0d). Each version provided 12 SuSiE signal pairs, three coefficient-based ABF comparisons and three P-value comparisons. In each run 90 regional probabilities and 2,160 conditional SNP probabilities agreed at the precision written. Cumulative sums agreed within 10⁻¹⁰. These inputs were synthetic. Each Java ABF run also checked 30 regional probabilities and 720 conditional probabilities against the direct R fits across both input formats.

### Public regional statistics

[Karjalainen et al.](https://www.nature.com/articles/s41586-024-07148-y) (R034) studied circulating metabolites and intrahepatic cholestasis of pregnancy with HyPrColoc. We used seven of their regional data pairs for a separate **software comparison** of ABF implementations. Different populations, trait scales, region definitions and prior choices limit biological interpretation. Do not use these ABF calls as a replication of the study.

The [fetcher](../../tools/literature/hyprcoloc_study_fetch.py) retrieves indexed GWAS Catalog and FinnGen R7 records for the full intervals. The [preparation script](../../tools/literature/hyprcoloc_study_prepare.py) matches unique GRCh38 positions and allele pairs, aligns effects to FinnGen ALT and drops invalid or ambiguous records. The [comparison](coloc-signals/native.py) squares the reported standard errors. It assumes standardized metabolite effects (`sdY=1`). Study-wide sample sizes (up to 136,016 for metabolites and 1,460 cases plus 172,286 controls for ICP) describe the inputs. Variant-specific sample sizes are unavailable and these coefficient fits use the supplied variance. Pooling all regions in one reporting group tests maximum selection only.

To repeat, use a fresh directory or point `--regions` at a previously downloaded directory containing `ranges.json` and the region files. Run once per permitted R installation. Set `LC_ALL=C` for R so tied SNPs sort by ASCII ID as in Java. Other collations can change tied ranks.

```sh
python tools/literature/hyprcoloc_study_fetch.py regions
python docs/literature/coloc-signals/native.py --java /path/to/java \
  --jar /path/to/omicsmatic.jar --rscript /path/to/Rscript --regions regions --out regional.json
```

The [recorded checks](coloc-signals/NATIVE.json) cover 35 hypothesis probabilities and 58,483 conditional SNP probabilities per version. All regional decisions, ranks, credible-set memberships and the group maximum agreed with both original R releases. The largest posterior difference was below 3.2 × 10⁻¹⁵ and cumulative differences stayed below 2.9 × 10⁻¹⁴. Compare the aligned input hashes before interpreting discrepancies.
