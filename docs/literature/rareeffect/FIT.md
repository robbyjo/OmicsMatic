# Fitting one gene with RareEffect

`rareeffect fit` estimates variant effects, prediction error variances and the direction and magnitude of gene-level heritability. Its inputs are a prepared gene dosage matrix and a separately fitted null model. The algorithm follows the SAIGE v1.5.2 snapshot archived for P141. [Publication software](https://zenodo.org/records/20933696)

```sh
omicsmatic rareeffect prepare --bfile cohort --groups genes.group --gene LDLR \
  --samples null.tsv --mac-threshold 10 --out LDLR-prepared
omicsmatic rareeffect fit --genotypes LDLR-prepared/genotypes.tsv \
  --variants LDLR-prepared/variants.tsv --null null.tsv --trait quantitative \
  --gene LDLR --chrom 19 --out LDLR-fit
```

The first column in the genotype table is `sample_id`. The other columns contain dosages for the internally modeled minor allele or the annotation-specific collapsed burden. The annotation table uses `variant` and `annotation` with one of `lof`, `missense` and `synonymous`. The prepare command also writes `flipped`, `POS`, `Allele1` and `Allele2`. Preserve these fields to report effects per copy of the ALT allele. Headers and sample or variant identifiers must be unique. Gzip-compressed tables are supported.

For a quantitative trait, supply `sample_id` and `residual` from the original step-one null. For a binary trait, supply `sample_id`, observed `phenotype` (0 or 1), fitted probability `mu` strictly between zero and one, and the original `offset`. The latter equals the fitted linear predictor minus its intercept. Omission uses the logit of the fitted probability and produces a warning. The fit intersects identifiers in null-model order. Residual variance uses every sample in the supplied null. To reproduce an existing mixed-model fit, export that fit’s null fields. Restrict samples before constructing the gene dosage matrix when matching a particular cohort.

## Statistical procedure

The quantitative working design is the prepared genotype matrix. For binary traits each sample’s design row is multiplied by the square root of `mu × (1 − mu)`, and its residual is standardized by the same square root. Each functional class supplies a profile likelihood estimate for the variance component and an independent method-of-moments estimate. With all three classes present, three joint moment equations and the residual variance equation give a ratio correction when both relevant moments are positive. The heritability numerator uses unweighted genotype sums of squares. See the original treatment of these scales. [Archived RareEffect implementation](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/R/RareEffect.R)

The default coefficient and prediction error variance are conditional on the estimated variance components. The full genotype precision matrix accounts for cross-class correlation when all three classes are present. Missing classes cause the original marginal calculation. Setting `--adaptive-ridge true` uses the archived five-step reweighting algorithm and its sampling-variance formula. For binary traits the original two-pass sparse Firth routine supplies the final effect when the absolute pre-correction effect reaches log(2). Its penalized pass can fall back to the unpenalized estimate after 50 iterations. The reported SE and PEV retain the convention of the preceding fit. [Archived Firth implementation](https://github.com/saigegit/SAIGE/blob/365deeff9149fc2b5a66da8fa3799637bcb30af3/R/Firth.R)

## Reading the results

- `effects.tsv` gives the ALT-oriented effect (`BETA`), its SE, PEV, the ALT-oriented pre-Firth coefficient and correction flag. `*_UR` rows describe the collapsed class and have undefined allele count and frequency.
- `heritability.tsv` gives the unsigned and signed estimates for the three annotations and their aggregate. The direction uses the internally coded, final effect weighted by allele count, with loss-of-function variants taking priority.
- `components.tsv` gives the working trace, optimized variance ratio, marginal and joint moments, and both ML and adjusted variance components. `manifest.yaml` records input hashes, sample counts, the full-null variance, optimizer mode and memory admission.
- `WARNINGS.txt` and standard error identify missing classes, sample mismatches, inferred offsets or Firth fallbacks. Exit 3 means an input or eligible set of samples/variants was unavailable. Exit 2 identifies malformed input, an inadmissible numerical model, or an output path already in use.

Java uses a dense singular-value decomposition and dense within-gene covariance matrices. An automatically estimated memory budget covers the decompressed text rows, retained tables and simultaneous matrix allocations. `--max-memory-mib` can lower that limit. When a single gene exceeds the allowance, use the original sparse R estimator with matching PLINK inputs and the original null RDA. At nearly flat likelihood maxima, eigensolver and optimizer roundoff can change the fitted variance ratio in its last digits. Comparisons retain absolute and relative differences for each reported numerical field. [Original workflows](ORIGINAL.md) · [Independent fit comparisons](FIT-COMPARISON.json) · [Study results](PAPERS.md)

## Verification on measured and released data

Sixteen quantitative and binary fits passed the comparison against the archived functions. Eight LDLR fits used measured expression in 445 GEUVADIS donors or recorded sex in 2,504 1000 Genomes participants, two minor-allele count thresholds and both effect estimators. Two further LDLR fits used null mixed models fitted independently by SAIGE using 399 public relationship markers across ten chromosomes. Recorded sex serves as a software control. Six archived example fits included three-annotation models and a deliberately reversed marker allele with consistently recoded dosage. [Input generation](../../../tools/literature/rareeffect/fit_ldlr_inputs.py) · [Restorable reference generations](FIT-REFERENCES.json)

All 990 finite values, 124 missing-value classifications and 936 identifiers or labels passed the recorded checks. Six variant estimates crossed the binary Firth threshold. Maximum absolute differences were 5.55 × 10⁻⁷ for effects, 2.39 × 10⁻⁷ for PEVs, and 2.03 × 10⁻⁹ for signed heritability. The largest absolute difference in the profile-likelihood variance ratio was 12.73 near its upper bound of 1,000,000. Across all cases the marginal and joint method-of-moments estimates differed by at most 3.56 × 10⁻¹³ and 1.31 × 10⁻¹⁵, respectively. Seven independent failure and warning cases checked both exit status and published output. The 91-file private archive preserves scientific inputs and per-gene products. [Per-field comparisons](FIT-COMPARISON.json) · [Diagnostics](FIT-DIAGNOSTICS.json) · [Retention](FIT-RETENTION.json)
