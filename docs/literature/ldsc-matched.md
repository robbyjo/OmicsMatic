# Matched SNP enrichment with stratified LDSC

Use `ldsc-tools matched` to compare the heritability per SNP in one or more annotations with that in matched random sets. The command runs the entire resampling and regression calculation in Java on prepared inputs. It fits one phenotype at a time.

[AJHG study P183, Figure 3A](https://pmc.ncbi.nlm.nih.gov/articles/PMC12824624/) compared three cortical cis-eQTL classes across 14 brain-related traits. In the joint analysis, lncRNA, circRNA and protein-coding lead SNPs enter alongside 53 baseline annotations. The paper specifies 100 repeats matched on minor allele frequency (MAF) and distance to a transcription start site (TSS), followed by a delta-method standard error. The [authors' commands](https://github.com/LiChen1990/lncRNA_circRNA_eQTL/blob/532bb9334753e4c753ca92c5d8afb34ec6215a97/Heritability_enrichment/LDSC_MESC.txt) describe LD score calculation and overlapping annotations. They do not give the matched draw list, bin boundaries, random seed or covariance calculation. The choices below are explicit so you can assess their effects. The examples are synthetic.

## Run an analysis

Start from three tab-separated files, in one genome build and a consistent ancestry and reference population. Use fresh output directories. To generate the example inputs, see [Reproduce the checks](#reproduce-the-checks).

```sh
java -jar omicsmatic.jar ldsc-tools matched --reference controls/joint/reference.tsv --statistics controls/joint/statistics.tsv --ld controls/joint/ld.tsv --targets lnc,circ,pcg --maf-cuts 0.05,0.2,0.35 --distance-cuts 1000,10000,50000 --seed 1729 --blocks 16 --repeats 100 --intercept free --controls simultaneous --out joint-out
java -jar omicsmatic.jar ldsc-tools matched --reference controls/single/reference.tsv --statistics controls/single/statistics.tsv --ld controls/single/ld.tsv --targets lnc,circ,pcg --maf-cuts 0.05,0.2,0.35 --distance-cuts 1000,10000,50000 --seed 1729 --blocks 12 --repeats 100 --intercept 1 --controls one-at-time --out single-out
```

In the first generated panel, the simulated lnc annotation yields a fold of about 2.10785 and a delta SE of 0.03589. The two examples use different synthetic panels. For a sensitivity analysis, change only the control mode on the **same** inputs and select another destination.

### Prepare the reference

Use the following leading columns in order, followed by one 0/1 column per annotation. All annotation columns enter the joint fit. Provide at least one fixed baseline. A SNP may belong to multiple annotations. Names in `--targets` select the columns to replace. Their order determines the random streams.

| Column | Meaning |
| --- | --- |
| SNP | Unique, nonmissing variant key without whitespace |
| CHR, BP | Numeric autosome 1–22 and positive base-pair position, sorted in genomic order |
| MAF | Reference minor allele frequency in (0, 0.5] |
| TSS_DISTANCE | Nonnegative integer distance in bases to the selected TSS |
| COUNTED | 1 for the reference set used in annotation counts, overlaps and SNP proportions |
| POOL | 1 for eligible random controls. Exclude members of **all** target sets |

Include the full scoring reference. A row with COUNTED equal to zero can still contribute LD. Specify the count universe deliberately, for example the common-variant subset used for the analysis. Verify the TSS definition, allele frequencies, QC and control exclusions before use.

### Prepare summary statistics and LD

- **Statistics** require `SNP N CHISQ WEIGHT_LD` in this exact order. Supply the complete regression subset in reference order, with positive per-SNP N, a nonnegative chi-square and the weighting LD score. The program applies the [native partitioned estimator](../vignettes/stratified-ldsc-workflow.md) with fixed initial weights. It performs no allele matching or outlier exclusion.
- **LD** requires `SNP PARTNER R2_ADJ`. Each regression SNP has its own list of reference partners on the same chromosome. Supply groups in statistics order and partners in reference order, with one self-pair of 1 per group. Both directions must be present when both variants are regression SNPs in each other's window. The reader uses directed rows and never fills in a reverse pair.
- **Use signed, bias-adjusted squared correlations** from the desired scoring window. For example, the authors specify a 1 cM window. A negative adjusted value is allowed. This input is neither signed correlation nor an already summed annotation LD score. Every absent pair contributes zero. Verify window completeness externally because an omitted off-diagonal pair is indistinguishable from a zero.

## Check what is being estimated

The MAF and distance cuts define joint strata. A value exactly on a cut belongs to the higher bin. The final bins include MAF 0.5 and all distances above the final cut. Use `none` for a single bin on an axis. A control cannot repeat within an annotation and draw. Different annotations have separate random streams and can share controls. Observed overlap counts are not forced on the draws. Sampling follows reference order with a partial Fisher–Yates shuffle and a separate Java Random stream per target. No stratum is relaxed or merged.

- `simultaneous` replaces all target columns in each replicate and fits one joint model per repeat.
- `one-at-time` replaces one target column per fit while holding the other original annotations fixed. With three targets and 100 repeats this fits 301 models including the observed joint model.

For every fit, recompute the changed annotation LD scores, counts and overlaps. A SNP's estimated contribution is the sum of the fitted coefficients for **every** annotation containing that SNP. Average those values over counted members of the target category. The conventional enrichment in `fits.tsv` divides the category's heritability share by its SNP share. The matched fold in `results.tsv` divides the observed per-SNP estimate X by the arithmetic mean Y of the corresponding control estimates.

For each block, recompute X and the mean Y from the paired delete fits. Estimate their covariance by multiplying the sum of centered delete cross-products by (B−1)/B for B blocks. The delta variance uses the gradient (1/Y, −X/Y²) and that covariance matrix. The two-sided 95% intervals use the standard normal approximation. The separate control Monte Carlo SE is the sample SD across draws divided by the square root of the repeat count. The reported delta SE is conditional on the draws. The method retains negative estimates.

## Warnings and actions

**Check `WARNINGS.md`, `analysis-status.json` and the manifest before interpreting the results.** Review `matches.tsv` for exact matches and bins, `fits.tsv` for each target and repeat (0 denotes observed), and `deletes.tsv` for each paired omission with one-based inclusive row bounds. If `weak_denominator` is true, the control mean's normal interval includes zero. Treat the fold interval as unstable. Review the underlying estimates and model before reporting any ratio.

- **Exit 3** skips a missing input. Restore the indicated file and rerun in a new directory.
- **Exit 2** rejects invalid input, inadequate matched pools, an unestimable full or block fit, a zero mean denominator or a capacity violation. No partial tables are admitted. Correct the input or model. Never discard failed replicates, delete blocks or truncate a GWAS to force a fit.

The native implementation retains the prepared estimator's limits, including eight million design cells and 500 million estimated Gram operations per model. The match and block-output limits are 50 million rows each. The retained sparse LD edges require additional memory. Assess capacity before attempting a genome-wide analysis. A full biobank-sized panel with 56 columns may exceed these bounds. No participant-level replication, historical software parity, cross-trait pooling or MESC analysis is implied.

## Reproduce the checks

Only validation requires Python and the upstream checkout. Use Python 3.12 with NumPy 1.26.4, SciPy 1.16.3 and pandas 2.2.3. From the project root, use a local JAR named `omicsmatic.jar` and the exact [CBIIT LDSC revision](https://github.com/CBIIT/ldsc/tree/6c673952cee74bd5c57aef1555a03b1c015399a0) in a directory called `ldsc`. If installation is unavailable, skip reference generation. Java needs only the prepared data.

```sh
python -B tools/literature/ldsc_matched/reference.py --source ldsc --out controls
python -B tools/literature/ldsc_matched/verify.py --java /usr/bin/java --jar omicsmatic.jar --controls controls --out comparison
```

Adjust the Java executable path for your operating system. The generator verifies upstream source hashes, then runs the original partitioned Hsq core. It uses an independent dense LD matrix, direct per-variant summation and a NumPy covariance calculation for the outer comparison. The verifier checks 57,700 sampled pairs, 606 target-level estimates and 8,484 deletion estimates across 402 fits. It compares IDs, bins and numeric results and records maximum errors. These are software checks on synthetic panels. The paper's original variant sets, windows, matching choices and per-repeat fits would be needed for a historical replay.
