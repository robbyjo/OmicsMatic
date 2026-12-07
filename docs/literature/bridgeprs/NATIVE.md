# Native BridgePRS locus models and scoring

Use `bridgeprs fit-locus` to train one discovery-population locus, `transfer-locus` to update it with target-population marginal effects and LD, and `score-weights` to apply deposited SNP effects to hard calls. The full two-population training workflow, including clumping, selection across loci and phenotype-based score combination, is available through [the historical adapter](ADAPTER.md). [Paper](https://doi.org/10.1038/s41588-023-01583-9) · [Cited software release](https://doi.org/10.5281/zenodo.8385983)

## Fit and transfer a locus

Prepare one whitespace-delimited summary file per locus and population. Give each file distinct `snp`, `effect.allele`, `ref.allele` and `beta` columns. Supply marginal effects oriented to the stated effect allele. Use a reference PLINK BED prefix and an optional two-column FID/IID keep file. At least ten selected people must be present to estimate covariance; intended inputs are diploid autosomal genotypes.

```sh
java -jar omicsmatic.jar bridgeprs fit-locus --variants source.tsv \
  --bfile eur-reference --keep eur-ids.txt --lambda 0.1 --s 1 --out source-fit
java -jar omicsmatic.jar bridgeprs transfer-locus --prior source-fit \
  --variants target.tsv --bfile afr-reference --keep afr-ids.txt \
  --prior-weight 0.68 --out target-fit
```

These parameter values are from the release's continuous-trait example. Choose parameters using your own training and tuning data. For a supplied dosage covariance matrix use `--ld covariance.tsv` and include effect-allele frequency `af` in the variant table. Start the matrix header with `snp`, label every row and column with variant IDs, and code each dosage to its stated effect allele. BED input estimates empirical covariance using pairwise complete observations. `--strand-check true` additionally allows single-base strand complements.

Each successful fit writes `weights.tsv` (including `posterior`) and the labelled `precision.tsv`. Keep these files together for transfer. The source precision is dosage covariance plus a diagonal term `lambda * (2 * af * (1 - af))^s`. Transfer uses target LD and the source precision, projects the full source information vector onto shared SNPs, and keeps target-panel frequencies strictly between 0.005 and 0.995. The v0.1 example replay starts from original clump membership and marginal GWAS effects and compares all selected chromosome 1 weights and source precision matrices. [Numerical results](NATIVE-LOCUS.json) · [Reproduction script](../../../tools/literature/bridgeprs/native_locus_compare.py)

## Apply deposited weights

```sh
java -jar omicsmatic.jar bridgeprs score-weights --bfile target \
  --weights trait.weights.gz --out trait-scores
java -jar omicsmatic.jar bridgeprs score-weights --bfile target \
  --models model-paths.tsv --out multiple-traits
```

The weight-file header is `snp effect.allele ref.allele effect`. The manifest header is `model<TAB>file`; paths are relative to that manifest or absolute. Match genome builds and variant IDs first. Output includes one row per person and scored model in `scores.tsv` and one coverage row per model in `model-coverage.tsv`. Review absent IDs and allele mismatches before interpretation, particularly for partial-chromosome panels. Use `--ignore-dup-ids true` to skip ambiguous duplicated genotype IDs and inspect their counts. A matching named effect allele reproduces the study's PLINK2 scoring even if the other allele label differs. Such rows receive an explicit warning.

`SCORE1_SUM` is the weighted dosage sum including mean-imputed missing calls. `DENOM` is twice the number of variants used; `SCORE1_AVG` divides the sum by that denominator. `ALLELE_CT` counts observed alleles, and `profile_score` multiplies that count by the full-precision average. The authors’ R code reads PLINK's printed average, so its final decimal places can differ. On a 64-person missing-genotype control the two profile calculations differed by at most 0.00000201. A second control reproduced the one-copy fallback when all founders lacked a genotype. [PLINK2 comparison](NATIVE-SCORING.json) · [Public model comparison](STUDY-PACKAGED.json)

**Exit 3 (skipped).** Restore the missing file named in `WARNINGS.md` and rerun with a fresh output directory.

**Exit 2 (failed).** Check the reported variant IDs, allele orientation, LD matrix, shrinkage parameters and sample overlap. A singular system, invalid input or empty set of scoreable alleles stops analysis. The manifest and warning file retain the reason.
